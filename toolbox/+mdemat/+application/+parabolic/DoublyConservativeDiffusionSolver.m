classdef DoublyConservativeDiffusionSolver < handle
    %DOUBLYCONSERVATIVEDIFFUSIONSOLVER Own a 1D periodic DoC evolution.
    %   Spatial mathematics lives in the actual DoC assembly. An ordinary
    %   ODE method owns accepted time, stages, history and continuation.
    %   AuxiliaryCoefficients are reconstructed only at the accepted endpoint;
    %   implicit/explicit trial q values never become solution state.
    properties (SetAccess=private)
        Space
        Integrator
        Assembly
        Solution = struct()
        Report = struct()
        Status = "READY"
    end
    properties (Dependent,SetAccess=private)
        Time
    end
    properties (Access=private)
        Running = false
    end
    methods
        function obj=DoublyConservativeDiffusionSolver(space,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                options.integrator = []
                options.assembly = []
                options.penaltyFactor (1,1) double {mustBeReal,mustBeFinite,mustBeGreaterThanOrEqual(options.penaltyFactor,3)} = 4
                options.quadratureDegree = []
                options.maxBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 128*1024^2
            end
            obj.Space=space;method=options.integrator;
            if isempty(method),method=mdemat.common.ode.Ssprk3Integrator();end
            if ~isa(method,'mdemat.common.ode.OdeIntegrator')||~isscalar(method)
                error('mdemat:potentialDiffusion:Integrator','Supply a concrete ordinary ODE integrator.');
            end
            obj.Integrator=method;assembly=options.assembly;
            if isempty(assembly)
                assembly=mdemat.custom.dg.DoublyConservativeLdgAssembly(space, ...
                    penaltyFactor=options.penaltyFactor,quadratureDegree=options.quadratureDegree,maxBytes=options.maxBytes);
            elseif ~isa(assembly,'mdemat.custom.dg.DoublyConservativeLdgAssembly')||~isscalar(assembly)||assembly.Space~=space
                error('mdemat:potentialDiffusion:Assembly','The actual DoC assembly must belong to this space.');
            end
            obj.Assembly=assembly;
        end
        function value=get.Time(obj),value=obj.Integrator.Time;end
        function reset(obj)
            obj.assertIdle();obj.Integrator.reset();obj.Assembly.reset();
            obj.Solution=struct();obj.Report=struct();obj.Status="READY";
        end
    end
    methods (Sealed)
        function [solution,report,continuation]=solve(obj,problem,interval,options)
            arguments
                obj
                problem (1,1) struct
                interval (1,2) double {mustBeReal,mustBeFinite}
                options.dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
                options.initialCoefficients = []
                options.history (1,1) logical = false
                options.maxAcceptedSteps (1,1) double {mustBeNonnegative} = Inf
                options.observer = []
                options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
                options.continuation (1,1) struct = struct()
                options.modelIdentity (1,1) struct = struct()
                options.checkpoint = []
            end
            obj.assertIdle();obj.Running=true;guard=onCleanup(@()obj.endRun()); %#ok<NASGU>
            obj.Solution=struct();obj.Report=struct();obj.Status="RUNNING";stage='Initialization';
            try
                obj.Integrator.reset();
                problem=obj.validateProblem(problem);identity=obj.spatialIdentity();
                if (~isempty(fieldnames(options.continuation))||~isempty(options.checkpoint))&&isempty(fieldnames(options.modelIdentity))
                    error('mdemat:potentialDiffusion:ModelIdentity', ...
                        'Declare the same nonempty modelIdentity from the initial run before requesting resume/checkpoint.');
                end
                initial=options.initialCoefficients;
                if isempty(initial),initial=obj.projectInitial(problem.Initial);end
                if ~isfloat(initial)||~isreal(initial)||~isequal(size(initial),[obj.Space.NGlobalDofs,1])||any(~isfinite(initial))
                    error('mdemat:potentialDiffusion:InitialShape','Initial coefficients must be a finite real ng-by-1 column.');
                end
                stage='Preparation';obj.Assembly.prepare();convection=[];
                if ~isempty(fieldnames(problem.Convection)),convection=obj.createConvectionAssembly();end
                ode=obj.createOdeProblem(problem,convection);stage='Integration';
                model=obj.continuationIdentity(problem,convection,options.modelIdentity);
                observer=[];
                if ~isempty(mdemat.common.execution.currentControl())||~isempty(options.observer),observer=@observe;end
                [U,execution,continuation]=obj.Integrator.solve(ode,initial,interval,dt=options.dt, ...
                    history=options.history,maxAcceptedSteps=options.maxAcceptedSteps, ...
                    observer=observer,runtime=options.runtime,continuation=options.continuation, ...
                    modelIdentity=model,checkpoint=options.checkpoint);
                stage='Finalization';q=obj.reconstructAuxiliary(U,problem);
                segmentInitial=initial;
                if ~isempty(fieldnames(options.continuation)),segmentInitial=options.continuation.State;end
                ell=obj.Space.integrationWeights();states=[segmentInitial,U];
                massStates=mdemat.common.fem.applyMass(obj.Space,obj.Space,states,maxBytes=obj.Assembly.MaxBytes);
                energy=sum(states.*massStates,1)/2;
                solution=struct('Type',"mdemat.potentialDiffusionSolution",'Space',obj.Space, ...
                    'U',U,'Coefficients',U,'AuxiliaryCoefficients',q,'Time',execution.FinalTime);
                report=execution;report.InitialMass=ell.'*segmentInitial;report.FinalMass=ell.'*U;
                report.MassChange=ell.'*(U-segmentInitial);report.InitialEnergy=energy(1);
                report.FinalEnergy=energy(2);report.MassScope='Current accepted integration segment';
                report.Method='DoC-LDG';report.BoundaryType='periodic';report.DiffusivityBound=problem.DiffusivityBound;
                report.PenaltyFactor=obj.Assembly.PenaltyFactor;report.SpatialDimension=1;
                report.QuadratureDegree=obj.Assembly.QuadratureDegree;
                report.ConvectionIncluded=~isempty(convection);report.SourceIncludedOnce=true;
                if ~isequaln(identity,obj.spatialIdentity())
                    obj.Assembly.reset();error('mdemat:potentialDiffusion:ConfigurationChanged','Spatial mathematics changed during the solve.');
                end
                obj.Solution=solution;obj.Report=report;obj.Status=string(execution.Status);
            catch failure
                if mdemat.common.execution.isStopped(failure)
                    control=mdemat.common.execution.currentControl();obj.Status="PARTIAL";
                    if ~isempty(control)&&~isempty(fieldnames(control.Snapshot))
                        obj.Solution=control.Snapshot.Value;obj.Report=control.Snapshot.Report;
                    end
                    rethrow(failure);
                end
                obj.Status="FAILED";obj.Solution=struct();
                obj.Report=struct('Status','FAILED','Stage',stage,'ErrorIdentifier',failure.identifier, ...
                    'ErrorMessage',failure.message,'AcceptedTime',obj.Integrator.Time, ...
                    'AcceptedStateAvailable',~isempty(obj.Integrator.State));rethrow(failure);
            end
            function observe(event,~)
                value=struct('Type',"mdemat.potentialDiffusionSolution",'Space',obj.Space, ...
                    'U',obj.Integrator.State,'Coefficients',obj.Integrator.State,'Time',event.Time);
                control=mdemat.common.execution.currentControl();
                if ~isempty(control)&&strcmp(event.Kind,'prepared')
                    control.addVisualization('InterpolationPolicy',"linearSamples");
                    control.prepareObservation(value,event);
                elseif ~isempty(control),control.replaceSnapshot(value,event);end
                if ~isempty(options.observer),options.observer(event,value);end
            end
        end
    end
    methods (Access=protected)
        function problem=validateProblem(~,problem)
            fields={'Type','Potential','Derivative','DiffusivityBound','Secant','Initial','Source','Convection','BoundaryType'};
            if ~isequal(sort(fieldnames(problem)),sort(fields(:)))|| ...
                    ~isequal(problem.Type,"mdemat.potentialDiffusionProblem")||~isequal(problem.BoundaryType,"periodic")
                error('mdemat:potentialDiffusion:Problem','Construct a current periodic model with potentialDiffusionProblem.');
            end
            problem=mdemat.application.parabolic.potentialDiffusionProblem(problem.Potential,problem.Derivative,problem.Initial, ...
                diffusivityBound=problem.DiffusivityBound,secant=problem.Secant,source=problem.Source,convection=problem.Convection);
        end
        function initial=projectInitial(obj,value)
            if isempty(obj.Space.Element.Recipe)
                initial=mdemat.common.fem.projectField(obj.Space,value);
            else
                initial=mdemat.common.fem.projectField(obj.Space,value,quadratureDegree=obj.Assembly.QuadratureDegree);
            end
        end
        function assembly=createConvectionAssembly(obj)
            assembly=mdemat.custom.dg.ConservationLawAssembly(obj.Space,boundaryType="periodic", ...
                quadratureDegree=obj.Assembly.QuadratureDegree,maxBytes=obj.Assembly.MaxBytes);
        end
        function ode=createOdeProblem(obj,problem,convection)
            % Detach spatial components: the integrator need not retain this
            % solution/report owner through a bound RHS reference cycle.
            diffusion=obj.Assembly;
            ode=struct('Rhs',@(t,U)combinedResidual(t,U,diffusion,convection,problem));
        end
        function q=reconstructAuxiliary(obj,U,problem)
            q=obj.Assembly.auxiliary(U,problem);
        end
        function value=spatialParameters(~),value=struct();end
    end
    methods (Access=private)
        function identity=continuationIdentity(obj,problem,convection,user)
            % Portable mathematical records bind checkpoints to coefficient
            % meaning, not to one transient Space handle or its tempname ID.
            transport=struct();
            if ~isempty(convection)
                transport=struct('Class',class(convection),'QuadratureDegree',convection.QuadratureDegree, ...
                    'BoundaryType',convection.BoundaryType,'Flux',convection.NumericalFlux.methodIdentity(), ...
                    'Algorithm',convection.algorithmIdentity());
            end
            source=struct('Kind','callback-described-by-user');
            if isnumeric(problem.Source),source=struct('Kind','constant','Value',problem.Source);end
            identity=struct('Type',"mdemat.potentialDiffusionNumerics",'Version',1,'User',user, ...
                'Space',mdemat.common.fem.describeSpace(obj.Space),'Assembly',obj.Assembly.algorithmIdentity(), ...
                'Application',struct('Class',class(obj),'Parameters',obj.spatialParameters()), ...
                'Transport',transport,'DiffusivityBound',problem.DiffusivityBound, ...
                'BoundaryType',problem.BoundaryType,'Source',source);
        end
        function value=spatialIdentity(obj)
            value=struct('Space',obj.Space.Identity,'Element',obj.Space.Element.algorithmIdentity(), ...
                'Parameters',obj.spatialParameters());
            if isprop(obj.Space.Mesh,'FaceToFaceTable'),value.PeriodicFaces=obj.Space.Mesh.FaceToFaceTable;end
        end
        function assertIdle(obj)
            if obj.Running,error('mdemat:potentialDiffusion:Running','The solver cannot be reentered or reset while running.');end
        end
        function endRun(obj),obj.Running=false;end
    end
end
function rhs=combinedResidual(time,U,diffusion,convection,problem)
rhs=diffusion.residual(U,time,problem);
if ~isempty(convection),rhs=rhs+convection.residual(U,time,problem.Convection);end
end
