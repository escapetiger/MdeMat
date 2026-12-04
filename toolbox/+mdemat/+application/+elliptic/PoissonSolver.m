classdef (Abstract) PoissonSolver < handle
    %POISSONSOLVER Own a fixed DG discretization of -Delta(u)=f.
    %   The mixed LDG form solves for (u,q), q=grad(u); PDG eliminates q.
    %   A periodic solve adds the physical zero-mean constraint. Geometry,
    %   basis and flux policy are fixed for this object; changing them needs
    %   a new solver. Different loads/traces reuse assembly and factors.
    %   See docs/mathematics/elliptic.md (P2-P6).
    properties (SetAccess=private)
        Space
        Method
        BoundaryType = ""
        Solution = struct()
        Report = struct()
        Status = "UNPREPARED"
    end
    properties (Access=private)
        PenaltyType
        ResidualTolerance
        CompatibilityTolerance
        Assembly
        Dual
        Matrix
        Weights
        Volume
        LinearSolver
        ProvidedLinearMethod = []
        Running = false
    end
    methods
        function obj=PoissonSolver(space,method,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                method (1,1) string {mustBeMember(method,["ldg","pdg"])}
                options.penaltyType (2,2) cell = {'boundary','right';'left',''}
                options.residualTolerance (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1e-10
                options.compatibilityTolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 1e-10
                options.linearSolver = []
            end
            obj.Space=space;obj.Method=method;obj.PenaltyType=options.penaltyType;
            obj.ResidualTolerance=options.residualTolerance;
            obj.CompatibilityTolerance=options.compatibilityTolerance;
            if ~isempty(options.linearSolver)&&~isa(options.linearSolver,'mdemat.common.linalg.LinearSolver')
                error('mdemat:elliptic:LinearMethod','Provide an actual concrete linear method.');
            end
            obj.ProvidedLinearMethod=options.linearSolver;
        end

        function prepare(obj,boundaryType)
            %PREPARE Build caches while idle; mathematical configuration stays fixed.
            % A failed candidate preserves committed caches and any prior solution.
            obj.assertIdle();obj.Running=true;
            runGuard=onCleanup(@()obj.endRun()); %#ok<NASGU>
            obj.Report=struct();obj.Status="RUNNING";
            try
                previousBoundary=obj.BoundaryType;hadMatrix=~isempty(obj.Matrix);
                obj.prepareOperators(boundaryType);
                obj.Status="READY";
                obj.Report=struct('Status','READY','Stage','Assembly', ...
                    'ReusedAssembly',hadMatrix&&previousBoundary==obj.BoundaryType, ...
                    'SolutionAvailable',~isempty(fieldnames(obj.Solution)));
            catch failure
                obj.Status="FAILED";
                obj.Report=struct('Status','FAILED','Stage','Assembly', ...
                    'ErrorIdentifier',failure.identifier,'ErrorMessage',failure.message, ...
                    'SolutionAvailable',~isempty(fieldnames(obj.Solution)));
                rethrow(failure);
            end
        end

        function [solution,report]=solve(obj,problem,options)
            arguments
                obj
                problem (1,1) struct
                options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
            end
            obj.assertIdle();obj.Running=true;
            runGuard=onCleanup(@()obj.endRun()); %#ok<NASGU>
            obj.Solution=struct();obj.Report=struct();obj.Status="RUNNING";
            tracker=[];stage='Initialization';
            try
                % Runtime validation belongs to this run's failure boundary.
                if mdemat.utils.analyze.hasProgress(options.runtime)
                    tracker=mdemat.custom.execution.runtimeReport(options.runtime,scheme=string(class(obj)));
                    tracker.phase('Initialization',true);
                end
                stage='Validation';
                validateProblem(problem);
                assemblyClock=tic;
                reused=obj.BoundaryType==problem.BoundaryType && ~isempty(obj.Matrix);
                stage='Assembly';obj.prepareOperators(problem.BoundaryType);
                space=obj.Space;nd=space.NDims;ng=space.NGlobalDofs;
                [force,sourceProjection]=mdemat.application.elliptic.internal.projectSource(space,problem.Force, ...
                    periodic=problem.BoundaryType=="periodic",compatibilityTolerance=obj.CompatibilityTolerance);
                if ~isequal(size(force),[ng,1]) || any(~isfinite(force(:)))
                    error('mdemat:elliptic:InvalidForce','The force must evaluate to one finite scalar field.');
                end
                primary=zeros(ng,1);gradientTrace=zeros(ng,nd);
                if problem.BoundaryType=="dirichlet"
                    trace=obj.Assembly.assembleBoundaryPair(eye(nd), ...
                        @(x)mdemat.application.internal.boundaryValues(problem.BoundaryValue,x,0));
                    for d=1:nd
                        primary=primary+trace{1,1}{d};gradientTrace(:,d)=trace{2,1}{d};
                    end
                end
                compatibility=struct();defect=obj.Weights.'*force;
                periodic=problem.BoundaryType=="periodic";
                if periodic
                    compatibility=mdemat.application.elliptic.internal.periodicCompatibility(space,force,obj.CompatibilityTolerance);
                    defect=compatibility.Integral;
                end
                rhs=obj.assembleLoad(force,primary,gradientTrace,obj.Dual);
                if periodic,rhs=[rhs;0];end
                assemblySeconds=toc(assemblyClock);
                if ~isempty(tracker),tracker.phase('Integration',true);end
                % A supplied handle can be shared by the caller. Rebind the
                % authoritative matrix after model callbacks, preserving a
                % matching cache while rejecting any stale external binding.
                obj.LinearSolver.setLhs(obj.Matrix);
                obj.enforceLinearTolerance(obj.LinearSolver);
                reusedFactor=obj.LinearSolver.IsPrecomputed;
                stage='Solve';solveClock=tic;[packed,stats]=obj.LinearSolver.solve(b=rhs);solveSeconds=toc(solveClock);
                if ~stats.converged,error('mdemat:elliptic:LinearSolve','The candidate does not satisfy the physical linear residual tolerance.');end
                if ~isempty(tracker),tracker.accepted(1,[]);tracker.phase('Finalization');end
                stage='Finalization';multiplier=0;
                if periodic,multiplier=packed(end);packed=packed(1:end-1);end
                [potential,gradient]=obj.recoverFields(packed,gradientTrace,obj.Dual);
                if ~isequal(size(potential),[ng,1])||~isequal(size(gradient),[ng,nd])|| ...
                        any(~isfinite(potential),'all')||any(~isfinite(gradient),'all')
                    error('mdemat:elliptic:CandidateShape','Recovered Poisson fields must be finite physical coefficient columns.');
                end
                solution=struct('Type',"mdemat.poissonSolution",'U',potential,'Q',gradient, ...
                    'Method',obj.Method,'BoundaryType',problem.BoundaryType);
                report=struct('Status','COMPLETED','Converged',stats.converged,'RelativeResidual',stats.relativeResidual, ...
                    'Method',obj.Method,'SystemSize',size(obj.Matrix,1),'MatrixNonzeros',nnz(obj.Matrix), ...
                    'SpatialDofs',ng,'Dimensions',nd,'PhysicalMean',(obj.Weights.'*potential)/obj.Volume, ...
                    'PeriodicMultiplier',multiplier,'ForcingIntegral',defect,'Compatibility',compatibility, ...
                    'SourceProjection',sourceProjection, ...
                    'AssemblySeconds',assemblySeconds,'SolveSeconds',solveSeconds, ...
                    'ReusedAssembly',reused, ...
                    'ReusedFactorization',reusedFactor&&isa(obj.LinearSolver,'mdemat.common.linalg.DirectSolver'), ...
                    'ReusedLinearSetup',reusedFactor,'LinearMethod',class(obj.LinearSolver));
                if ~isempty(tracker),report.Runtime=tracker.finish('COMPLETED');end
                obj.Solution=solution;obj.Report=report;obj.Status="COMPLETED";
            catch failure
                obj.Status="FAILED";obj.Solution=struct();
                obj.Report=struct('Status','FAILED','Stage',stage, ...
                    'ErrorIdentifier',failure.identifier,'ErrorMessage',failure.message, ...
                    'SolutionAvailable',false);
                if ~isempty(tracker),tracker.finish('FAILED',failure.identifier,failure.message);end
                rethrow(failure);
            end
            clear runGuard
            accepted=solution;accepted.Space=obj.Space;
            mdemat.common.execution.acceptBoundary(struct('Kind','solved','Time',[], ...
                'Status','COMPLETED','Algorithm',class(obj)),accepted,report);
        end

        function reset(obj)
            %RESET Release owned numerical caches while preserving configuration.
            obj.assertIdle();
            obj.Assembly=[];obj.Dual=[];obj.Matrix=[];obj.Weights=[];obj.Volume=[];
            obj.LinearSolver=[];obj.BoundaryType="";obj.Solution=struct();obj.Report=struct();
            obj.Status="UNPREPARED";
        end
    end
    methods (Abstract,Access=protected)
        [matrix,constraint,nullVector]=assembleSystem(obj,dual,weights,constant)
        rhs=assembleLoad(obj,force,primary,gradientTrace,dual)
        [potential,gradient]=recoverFields(obj,packed,gradientTrace,dual)
    end
    methods (Access=protected)
        function assembly=createAssembly(~,space,boundaryType,penalty)
            assembly=mdemat.custom.dg.AdjointAssembly(space,char(boundaryType),penalty);
        end
        function linear=createLinearSolver(obj,~)
            % Mathematical component selection, called by real assembly.
            linear=obj.ProvidedLinearMethod;
            if isempty(linear)
                linear=mdemat.common.linalg.DirectSolver(nnzTh=Inf,condTh=Inf,tol=obj.ResidualTolerance);
            end
        end
    end
    methods (Access=private)
        function prepareOperators(obj,boundaryType)
            %PREPARE Build the fixed differential blocks, independently of f/g.
            arguments
                obj
                boundaryType (1,1) string {mustBeMember(boundaryType,["periodic","dirichlet"])}
            end
            if obj.BoundaryType==boundaryType && ~isempty(obj.Matrix),return;end
            space=obj.Space;nd=space.NDims;ng=space.NGlobalDofs;
            assembly=obj.createAssembly(space,boundaryType,obj.PenaltyType);
            dual=assembly.assemblePair(eye(nd));
            weights=space.integrationWeights();
            constant=mdemat.common.fem.projectField(space,1);
            volume=sum(weights.'*constant);
            [matrix,constraint,nullVector]=obj.assembleSystem(dual,weights,constant);
            n=numel(nullVector);
            if ~isnumeric(matrix)||~isequal(size(matrix),[n,n])|| ...
                    numel(constraint)~=n||any(~isfinite(matrix),'all')|| ...
                    any(~isfinite(constraint),'all')||any(~isfinite(nullVector),'all')
                error('mdemat:elliptic:CandidateSystem','The discrete Poisson system and gauge must be finite and dimensionally consistent.');
            end
            if boundaryType=="periodic"
                matrix=[matrix,nullVector;constraint.',0];
            end
            % Commit a complete candidate; failed assembly leaves old work valid.
            linear=obj.createLinearSolver(matrix);
            if ~isa(linear,'mdemat.common.linalg.LinearSolver')
                error('mdemat:elliptic:LinearMethod','The assembly must return an actual concrete linear method.');
            end
            obj.enforceLinearTolerance(linear);
            linear.setLhs(matrix);
            obj.Assembly=assembly;obj.Dual=dual;obj.Matrix=matrix;
            obj.Weights=weights;obj.Volume=volume;obj.LinearSolver=linear;
            obj.BoundaryType=boundaryType;
            obj.Solution=struct();obj.Report=struct();
        end

        function enforceLinearTolerance(obj,linear)
            % The application may require a stricter accuracy than the
            % component's default. Never silently weaken its own contract.
            if linear.KrylovOpts.tol>obj.ResidualTolerance||linear.AbsoluteTolerance>0
                linear.setOptions(struct('tol',min(linear.KrylovOpts.tol,obj.ResidualTolerance), ...
                    'absoluteTolerance',0));
            end
        end

        function assertIdle(obj)
            if obj.Running,error('mdemat:elliptic:Busy','An active Poisson operation cannot be reentered, prepared or reset from its callbacks.');end
        end
        function endRun(obj)
            obj.Running=false;
        end
    end
end

function validateProblem(problem)
expected=sort({'Type';'Force';'BoundaryType';'BoundaryValue'});
if ~isequal(sort(fieldnames(problem)),expected)||~isequal(problem.Type,"mdemat.poissonProblem")
    error('mdemat:elliptic:InvalidProblem','Use poissonProblem to create a problem with the supported schema.');
end
mdemat.application.elliptic.poissonProblem(problem.Force, ...
    boundaryType=problem.BoundaryType,boundaryValue=problem.BoundaryValue);
end
