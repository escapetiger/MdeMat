classdef ConservationLawSolver < handle
    %CONSERVATIONLAWSOLVER Conservative nonlinear DG with actual ODE methods.
    %   solve(problem,[t0,tFinal],dt=...) uses a fixed anchored schedule.
    %   cfl=... instead uses the existing common owner schedule, recomputing
    %   the characteristic scale at every accepted state and capping it by
    %   dt. This is a resolution policy, not a stability certificate for all
    %   high-order spaces, source terms or temporal methods.
    %
    %   The actual integrator owns accepted states and required history.
    %   Model callbacks are rebound on every fresh run. To resume/checkpoint,
    %   declare a plain modelIdentity on the initial run and all later runs;
    %   anonymous-function text alone cannot identify captured physical data.
    properties (SetAccess=private)
        Space
        Integrator
        NumericalFlux
        Assembly = []
        Solution = struct()
        Report = struct()
        Status = "READY"
    end
    properties (Dependent,SetAccess=private)
        Time
    end
    properties (Access=private)
        QuadratureDegree
        MaxBytes
        Running = false
    end
    methods
        function obj=ConservationLawSolver(space,integrator,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                integrator (1,1) mdemat.common.ode.OdeIntegrator = mdemat.common.ode.Ssprk3Integrator()
                options.numericalFlux (1,1) mdemat.custom.dg.NumericalFlux = mdemat.custom.dg.RusanovFlux()
                options.quadratureDegree = []
                options.maxBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 128*1024^2
            end
            obj.Space=space;obj.Integrator=integrator;obj.NumericalFlux=options.numericalFlux;
            obj.QuadratureDegree=options.quadratureDegree;obj.MaxBytes=options.maxBytes;
        end
        function value=get.Time(obj),value=obj.Integrator.Time;end
    end
    methods (Sealed)
        function [solution,report,continuation]=solve(obj,problem,interval,options)
            arguments
                obj
                problem (1,1) struct
                interval (1,2) double {mustBeReal,mustBeFinite}
                options.dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
                options.cfl = []
                options.history (1,1) logical = false
                options.maxHistory (1,1) double {mustBeNonnegative} = Inf
                options.maxAcceptedSteps (1,1) double {mustBeNonnegative} = Inf
                options.continuation (1,1) struct = struct()
                options.modelIdentity (1,1) struct = struct()
                options.observer = []
                options.sample = []
                options.checkpoint = []
                options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
            end
            if obj.Running,error('mdemat:conservation:Running','The conservation-law owner is already running.');end
            obj.Running=true;guard=onCleanup(@()obj.endRun());
            obj.Solution=struct();obj.Report=struct();obj.Status="RUNNING";
            started=tic;
            try
                problem=obj.validateProblem(problem);
                if interval(2)<interval(1),error('mdemat:conservation:Interval','Use an ordered forward interval.');end
                cfl=options.cfl;
                if ~isempty(cfl)&&~(isnumeric(cfl)&&isscalar(cfl)&&isreal(cfl)&&isfinite(cfl)&&cfl>0)
                    error('mdemat:conservation:Cfl','cfl must be empty or a positive finite scalar.');
                end
                if ~mdemat.utils.base.isPlainValue(options.modelIdentity)
                    error('mdemat:conservation:ModelIdentity','modelIdentity must contain ordinary values, not resources or callbacks.');
                end
                if (~isempty(fieldnames(options.continuation))||~isempty(options.checkpoint))&&isempty(fieldnames(options.modelIdentity))
                    error('mdemat:conservation:ModelIdentity','Declare the same nonempty modelIdentity from the initial run before requesting resume/checkpoint.');
                end
                mathematics=obj.currentIdentity();
                clock=tic;assembly=obj.createAssembly(problem);assembly.prepare();assemblySeconds=toc(clock);
                assemblyIdentity=assembly.algorithmIdentity();assertMathematics();
                initial=obj.projectInitial(problem);obj.validateCoefficients(initial,problem.Components);assertMathematics();
                identity=struct('Space',mdemat.common.fem.describeSpace(obj.Space), ...
                    'Components',problem.Components,'BoundaryType',problem.BoundaryType, ...
                    'User',options.modelIdentity);
                method=struct('Class',class(obj),'Version',1,'Parameters',obj.algorithmParameters(), ...
                    'TimeMethod',obj.Integrator.configuration(),'Flux',obj.NumericalFlux.methodIdentity(), ...
                    'Assembly',assemblyIdentity,'QuadratureDegree',assembly.QuadratureDegree,'Cfl',cfl);
                if ~mdemat.utils.base.isPlainValue(method),error('mdemat:conservation:MethodIdentity','Method parameters must be ordinary values.');end
                equation=obj.prepareEquation(problem,assembly);assertMathematics();
                [boundRhs,releaseRhs]=obj.guardRhs(equation.Rhs,mathematics,assembly,assemblyIdentity);
                rhsGuard=onCleanup(releaseRhs); %#ok<NASGU>
                equation.Rhs=boundRhs;
                integrator=obj.Integrator;initialized=false;proposals=0;
                stepper=struct('Prepare',@prepare,'Advance',@advance, ...
                    'Capture',@capture,'DelegatedClock',@(~)integrator.Time, ...
                    'StateValueSafe',true,'WorkValueSafe',true);
                schedule="fixed-anchored";
                if ~isempty(cfl),schedule="owner";stepper.Propose=@propose;end
                observer=[];
                if ~isempty(mdemat.common.execution.currentControl())||~isempty(options.observer),observer=@observe;end
                obj.Assembly=assembly;
                [coefficients,timeReport,continuation]=mdemat.common.execution.evolve( ...
                    equation,initial,interval,stepper,stepSize=options.dt,schedule=schedule, ...
                    continuation=options.continuation,maxAcceptedSteps=options.maxAcceptedSteps, ...
                    modelIdentity=identity,methodIdentity=method,observer=observer, ...
                    sample=options.sample,checkpoint=options.checkpoint,runtime=options.runtime, ...
                    history=options.history,maxHistory=options.maxHistory);
                assertMathematics();obj.validateCoefficients(coefficients,problem.Components);
                if integrator.Time~=timeReport.FinalTime||~isequaln(integrator.State,coefficients)
                    error('mdemat:conservation:AcceptedState','The published coefficients and delegated accepted state differ.');
                end
                solution=struct('Type',"mdemat.conservationLawSolution",'U',coefficients, ...
                    'Time',timeReport.FinalTime,'Components',problem.Components,'Method',integrator.Method);
                initialMass=assembly.integral(initial);finalMass=assembly.integral(coefficients);
                report=struct('Time',timeReport,'AssemblySeconds',assemblySeconds, ...
                    'TotalSeconds',toc(started),'InitialMass',initialMass,'FinalMass',finalMass, ...
                    'MassChange',finalMass-initialMass,'MassScope','Relative to the model initial physical field', ...
                    'BoundaryType',problem.BoundaryType,'Schedule',schedule, ...
                    'CflProposals',proposals,'CflStabilityCertified',false);
                obj.Solution=solution;obj.Report=report;obj.Status=string(timeReport.Status);
            catch failure
                if mdemat.common.execution.isStopped(failure)
                    control=mdemat.common.execution.currentControl();obj.Status="PARTIAL";
                    if ~isempty(control)&&~isempty(fieldnames(control.Snapshot))
                        obj.Solution=control.Snapshot.Value;obj.Report=control.Snapshot.Report;
                    end
                    rethrow(failure);
                end
                obj.Status="FAILED";obj.Report=struct('Status','FAILED', ...
                    'ErrorIdentifier',failure.identifier,'ErrorMessage',failure.message);
                rethrow(failure);
            end
            clear guard

            function observe(event,payload)
                control=mdemat.common.execution.currentControl();
                if ~isempty(control)||~isempty(options.observer)
                    value=struct('Type',"mdemat.conservationLawSolution",'Space',obj.Space, ...
                        'U',integrator.State,'Time',event.Time,'Components',problem.Components,'Method',integrator.Method);
                    if ~isempty(control)&&~strcmp(event.Kind,'prepared'),control.replaceSnapshot(value,event);end
                    if ~isempty(options.observer)
                        if isempty(options.sample),payload=value;end
                        options.observer(event,payload);
                    end
                end
            end

            function work=prepare(p,accepted,time,memory)
                assertMathematics();
                if isempty(memory),integrator.initialize(p,accepted,time,modelIdentity=identity);
                else,integrator.restore(p,memory,modelIdentity=identity);end
                if integrator.Time~=time||~isequaln(integrator.State,accepted)
                    error('mdemat:conservation:ContinuationState','Continuation method and accepted state differ.');
                end
                assertMathematics();initialized=true;work=[];
            end
            function [value,work,info]=advance(~,accepted,ends,~)
                assertMathematics();
                if integrator.Time~=ends(1)||~isequaln(integrator.State,accepted)
                    error('mdemat:conservation:AcceptedState','Driver and temporal accepted states differ before advancing.');
                end
                [value,info]=integrator.advance(ends(2));assertMathematics();work=[];
            end
            function target=propose(~,accepted,time,~)
                assertMathematics();
                proposed=obj.proposeStep(assembly,problem,accepted,time,cfl,options.dt);
                assertMathematics();proposals=proposals+1;target=min(interval(2),time+proposed);
            end
            function memory=capture(~)
                assertMathematics();
                if ~initialized,error('mdemat:conservation:Preparation','A new temporal run was not initialized.');end
                memory=integrator.snapshot();assertMathematics();
            end
            function assertMathematics()
                if ~isequaln(mathematics,obj.currentIdentity())||~isequaln(assemblyIdentity,assembly.algorithmIdentity())
                    error('mdemat:conservation:ConfigurationChanged','Numerical mathematics must remain fixed during one solve, including its observers.');
                end
            end
        end
    end
    methods (Access=protected)
        function parameters=algorithmParameters(~),parameters=struct();end
        function problem=validateProblem(~,problem)
            names={'Type','Flux','WaveSpeed','Initial','Components','Source','BoundaryType','BoundaryState'};
            if ~isequal(sort(fieldnames(problem)),sort(names(:)))|| ...
                    ~isequal(problem.Type,"mdemat.conservationLawProblem")
                error('mdemat:conservation:Problem','Use conservationLawProblem to construct model data.');
            end
            problem=mdemat.application.hyperbolic.conservationLawProblem(problem.Flux,problem.WaveSpeed,problem.Initial, ...
                components=problem.Components,source=problem.Source,boundaryType=problem.BoundaryType,boundaryState=problem.BoundaryState);
        end
        function initial=projectInitial(obj,problem)
            m=problem.Components;
            if isnumeric(problem.Initial)
                % Scalar FE values carry system variables as independent
                % field columns, rather than intrinsic vector components.
                initial=obj.Space.fit(reshape(problem.Initial,1,m));
            elseif isempty(obj.Space.Element.Recipe)
                initial=obj.Space.fit(@(X)initialSamples(problem.Initial,X,m,false));
            else
                initial=obj.Space.fit(@(X)initialSamples(problem.Initial,X,m,true));
            end
        end
        function assembly=createAssembly(obj,problem)
            assembly=mdemat.custom.dg.ConservationLawAssembly(obj.Space,obj.NumericalFlux, ...
                boundaryType=problem.BoundaryType,quadratureDegree=obj.QuadratureDegree,maxBytes=obj.MaxBytes);
        end
        function equation=prepareEquation(~,problem,assembly)
            equation=struct('Rhs',@(time,C)assembly.residual(C,time,problem));
        end
        function step=proposeStep(~,assembly,problem,accepted,time,cfl,maximum)
            suggested=assembly.suggestStep(accepted,time,problem,cfl);
            step=min(maximum,suggested);
        end
    end
    methods (Sealed,Access=protected)
        function validateCoefficients(obj,value,components)
            if ~isfloat(value)||~isreal(value)||~isequal(size(value),[obj.Space.NGlobalDofs,components])||any(~isfinite(value),'all')
                error('mdemat:conservation:Candidate','A conservation-law state must be finite real ng-by-components coefficients.');
            end
        end
    end
    methods (Access=private)
        function [rhs,release]=guardRhs(obj,actual,expected,assembly,assemblyIdentity)
            % This factory has a separate workspace from solve and its guards.
            % The numerical method may retain RHS after solve; releasing obj
            % at scope exit removes this additional owner reference cycle.
            rhs=@evaluate;release=@detach;
            function value=evaluate(time,C)
                check();value=actual(time,C);check();
            end
            function check()
                if ~isempty(obj)&&(~isequaln(expected,obj.currentIdentity())|| ...
                        ~isequaln(assemblyIdentity,assembly.algorithmIdentity()))
                    error('mdemat:conservation:ConfigurationChanged','Numerical mathematics changed during a trial residual.');
                end
            end
            function detach()
                obj=[];
            end
        end
        function identity=currentIdentity(obj)
            parameters=obj.algorithmParameters();
            if ~isstruct(parameters)||~isscalar(parameters)||~mdemat.utils.base.isPlainValue(parameters)
                error('mdemat:conservation:MethodIdentity','Method parameters must be a scalar ordinary-value record.');
            end
            identity=struct('Class',class(obj),'Parameters',parameters, ...
                'Space',obj.Space.Identity,'Element',obj.Space.Element.algorithmIdentity(), ...
                'TimeMethod',obj.Integrator.configuration(),'Flux',obj.NumericalFlux.methodIdentity());
            if isprop(obj.Space.Mesh,'FaceToFaceTable'),identity.PeriodicFaces=obj.Space.Mesh.FaceToFaceTable;end
        end
        function endRun(obj),obj.Running=false;end
    end
end
function value=initialSamples(callback,X,m,native)
value=callback(X);
if ~isnumeric(value)||~isreal(value)||~isequal(size(value),[m,size(X,2)])||any(~isfinite(value),'all')
    error('mdemat:conservation:InitialSamples','Initial(X) must return finite real components-by-points samples.');
end
value=double(value);
if native,value=reshape(value.',1,size(X,2),1,m);end
end
