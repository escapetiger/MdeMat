classdef (Abstract) AdvectionSolver < handle
    %ADVECTIONSOLVER Own accepted DG transport runs; concrete methods own space stages.
    properties (SetAccess=private)
        Space
        Integrator
        Method
        Solution = struct()
        Report = struct()
        Status = "READY"
    end
    properties (Access=private)
        Running = false
    end
    methods
        function obj=AdvectionSolver(space,integrator,method)
            arguments
                space (1,1) mdemat.common.fem.Space
                integrator (1,1) mdemat.common.dae.structured.ConstrainedIntegrator
                method (1,1) string
            end
            obj.Space=space;obj.Integrator=integrator;obj.Method=method;
        end
    end
    methods (Sealed)
        function [solution,report,history]=solve(obj,problem,options)
            arguments
                obj
                problem (1,1) struct
                options.dt (1,1) double {mustBeFinite,mustBePositive}
                options.storeHistory (1,1) logical = false
                options.maxSteps (1,1) double {mustBeNonnegative} = Inf
                options.checkpoint (1,1) struct = struct()
                options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
                options.observer = []
            end
            if obj.Running,error('mdemat:advection:Running','The transport owner is already running.');end
            obj.Running=true;guard=onCleanup(@()obj.endRun());
            obj.Status="RUNNING";obj.Solution=struct();obj.Report=struct();
            space=obj.Space;integrator=obj.Integrator;tracker=[];callback=[];
            if mdemat.utils.analyze.hasProgress(options.runtime),callback=@observe;end
            try
                [problem,velocity,velocityWeights,specular]=normalizeProblem(problem,space.NDims);
                nFields=size(velocity,2);
                checkpoint=options.checkpoint;binding=[];
                if specular
                    binding=struct('Method',obj.Method,'Velocity',velocity, ...
                        'VelocityWeights',velocityWeights,'Space',mdemat.common.fem.describeSpace(space));
                    checkpoint=unwrapSpecularCheckpoint(checkpoint,binding);
                    % FE recipe fields use a separate field axis; the public
                    % kinetic callback always remains velocity-by-point.
                    native=~isempty(space.Element.Recipe);
                    initialValue=@(X)specularInitial(problem.Initial,X,nFields,native);
                else
                    initialValue=problem.Initial;
                end
                if specular
                    initial=obj.projectSpecularInitial(initialValue);
                else
                    initial=obj.projectInitial(initialValue);
                end
                if size(initial,2)~=nFields
                    error('mdemat:hyperbolic:InitialShape','Initial projection must retain one field per declared velocity.');
                end
                mdemat.application.internal.validateCoefficients(initial,[space.NGlobalDofs,nFields]);
                assemblyClock=tic;
                [linear,source,mass]=obj.prepareSpatialOperator(problem,velocity);
                assemblySeconds = toc(assemblyClock);
                fieldObserver=[];
                if ~isempty(mdemat.common.execution.currentControl())||~isempty(options.observer),fieldObserver=@observeField;end
                [coefficients, timeReport, history] = mdemat.common.dae.structured.integrateLinear( ...
                    initial, integrator, dt=options.dt, mass=mass, linear=linear, source=source, ...
                    storeHistory=options.storeHistory, maxSteps=options.maxSteps, ...
                    checkpoint=checkpoint, callback=callback,observer=fieldObserver);
                [coefficients,history]=obj.recoverSolution(coefficients,history);
                mdemat.application.internal.validateCoefficients(coefficients,[space.NGlobalDofs,nFields]);
                validateHistory(history,coefficients,options.storeHistory,timeReport.FinalTime);
                weights = space.integrationWeights();
                segmentInitial = initial;
                if ~isempty(fieldnames(checkpoint)), segmentInitial = reshape(checkpoint.State,size(initial)); end
                solution = struct('Type', "mdemat.advectionSolution", 'U', coefficients, ...
                    'Time', timeReport.FinalTime, 'Method', obj.Method);
                report = struct('Time', timeReport, 'AssemblySeconds', assemblySeconds, ...
                    'InitialMass', (weights.'*initial)*velocityWeights, 'FinalMass', (weights.'*coefficients)*velocityWeights, ...
                    'MassChange', (weights.'*(coefficients-initial))*velocityWeights, 'BoundaryType', problem.BoundaryType, ...
                    'MassScope','Relative to the problem initial field', ...
                    'SegmentInitialMass',(weights.'*segmentInitial)*velocityWeights, ...
                    'SegmentMassChange',(weights.'*(coefficients-segmentInitial))*velocityWeights);
                if specular
                    solution.Velocity=velocity;solution.VelocityWeights=velocityWeights;
                    report.Velocity=velocity;report.VelocityWeights=velocityWeights;
                    report.InitialComponentMass=weights.'*initial;
                    report.FinalComponentMass=weights.'*coefficients;
                    report.ComponentMassChange=weights.'*(coefficients-initial);
                    report.SegmentInitialComponentMass=weights.'*segmentInitial;
                    report.SegmentComponentMassChange=weights.'*(coefficients-segmentInitial);
                    report.MassScope='Velocity-quadrature-weighted physical mass relative to the problem initial field';
                    report.Time.Checkpoint=struct('Type',"mdemat.specularAdvectionCheckpoint", ...
                        'Version',1,'Method',binding.Method,'Velocity',binding.Velocity, ...
                        'VelocityWeights',binding.VelocityWeights,'Space',binding.Space, ...
                        'Evolution',timeReport.Checkpoint);
                end
                if ~isempty(tracker)
                    status = 'COMPLETED';
                    if ~timeReport.Completed, status = 'PARTIAL'; end
                    report.Runtime = tracker.finish(status);
                    report.Runtime.CompletedHorizon = timeReport.Completed;
                    report.Runtime.Scope = 'Accepted ODE segment; spatial assembly is timed separately';
                end
                obj.Solution=solution;obj.Report=report;
                if timeReport.Completed,obj.Status="COMPLETED";else,obj.Status="PARTIAL";end
            catch failure
                if mdemat.common.execution.isStopped(failure)
                    control=mdemat.common.execution.currentControl();obj.Status="PARTIAL";
                    if ~isempty(control)&&~isempty(fieldnames(control.Snapshot))
                        obj.Solution=control.Snapshot.Value;obj.Report=control.Snapshot.Report;
                    end
                    if ~isempty(tracker)
                        runtime=tracker.finish('PARTIAL');
                        if ~isempty(control),control.recordProcess(runtime,obj.Solution);end
                    end
                    rethrow(failure);
                end
                if ~isempty(tracker)
                    try
                        tracker.finish('FAILED',failure.identifier,failure.message);
                    catch observationFailure
                        failure=addCause(failure,observationFailure);
                    end
                end
                obj.Status="FAILED";obj.Report=struct('Status','FAILED','ErrorIdentifier',failure.identifier,'ErrorMessage',failure.message);rethrow(failure);
            end
            clear guard
            function observeField(event,payload)
                if isempty(payload),return;end
                value=struct('Type',"mdemat.advectionSolution",'Space',space,'U',payload, ...
                    'Time',event.Time,'Method',obj.Method);
                if specular
                    value.Velocity=velocity;value.VelocityWeights=velocityWeights;
                    value.BoundaryType="reflecting";
                end
                control=mdemat.common.execution.currentControl();
                if ~isempty(control)&&~strcmp(event.Kind,'prepared'),control.replaceSnapshot(value,event);end
                if ~isempty(options.observer),options.observer(event,value);end
            end
            function observe(event)
                if strcmp(event.phase, 'initialized')
                    tracker = obj.createRuntimeReporter(options.runtime, ...
                        initialTime=event.time, finalTime=event.finalTime, ...
                        scheme=class(obj), integrator=class(integrator));
                    tracker.phase('Initialization', true);
                    tracker.phase('Integration');
                else
                    tracker.accepted(event.step, event.time);
                end
            end
        end
    end
    methods (Access=protected)
        function reporter=createRuntimeReporter(~,settings,varargin)
            reporter=mdemat.custom.execution.runtimeReport(settings,varargin{:});
        end
        function initial=projectInitial(obj,value)
            initial=obj.Space.fit(value);
        end
        function initial=projectSpecularInitial(obj,value)
            % Physical L2 projection needs values only, including for cells
            % whose canonical duals contain derivatives. Never invent a zero
            % derivative jet for a nonconstant supplied distribution.
            % The application working state is a dense DOF-by-field array;
            % native FE reconstruction reshapes its separate cell/field axes.
            % Sparse assembly operators and FEM projection remain unchanged.
            initial=full(mdemat.common.fem.projectField(obj.Space,value));
        end
        function [coefficients,history]=recoverSolution(~,coefficients,history)
            % The default numerical state already uses physical scalar DOFs.
            % A specialized transport method can recover both endpoint and
            % retained physical fields here; the owner validates them together.
        end
    end
    methods (Abstract,Access=protected)
        [linear,source,mass]=prepareSpatialOperator(obj,problem,velocity)
    end
    methods (Access=private)
        function endRun(obj),obj.Running=false;end
    end
end

function validateHistory(history,coefficients,storeHistory,finalTime)
required={'Time','Coefficients','CoefficientShape','Stored'};
if ~isstruct(history)||~isscalar(history)||~all(isfield(history,required))|| ...
        ~islogical(history.Stored)||~isscalar(history.Stored)||history.Stored~=storeHistory|| ...
        ~isequal(history.CoefficientShape,size(coefficients))|| ...
        ~isfloat(history.Time)||~isreal(history.Time)||~isvector(history.Time)|| ...
        isempty(history.Time)||any(~isfinite(history.Time),'all')||any(diff(history.Time(:))<=0)
    error('mdemat:advection:InvalidHistory','Recovered transport history has invalid fields, time axes or coefficient shape.');
end
if ~storeHistory
    if ~isempty(history.Coefficients)
        error('mdemat:advection:InvalidHistory','A disabled history must not publish retained coefficient fields.');
    end
    return
end
expected=[numel(coefficients),numel(history.Time)];
if ~isfloat(history.Coefficients)||~isequal(size(history.Coefficients),expected)|| ...
        any(~isfinite(history.Coefficients),'all')||history.Time(end)~=finalTime|| ...
        ~isequal(history.Coefficients(:,end),coefficients(:))
    error('mdemat:advection:InvalidHistory','Recovered transport history must retain finite fields and the published endpoint.');
end
end

function [problem,velocity,weights,specular]=normalizeProblem(problem,dimension)
legacy=sort({'Type';'Velocity';'Initial';'BoundaryType';'BoundaryValue'});
specular=false;
if isequal(sort(fieldnames(problem)),legacy)&&isequal(problem.Type,"mdemat.advectionProblem")
    problem=mdemat.application.hyperbolic.advectionProblem(problem.Velocity,problem.Initial, ...
        boundaryType=problem.BoundaryType,boundaryValue=problem.BoundaryValue);
    velocity=mdemat.application.hyperbolic.internal.velocityVector(problem.Velocity,dimension);
    weights=1;
elseif isequal(sort(fieldnames(problem)),sort([legacy;{'VelocityWeights'}]))&& ...
        isequal(problem.Type,"mdemat.specularTransportProblem")&& ...
        isequal(problem.BoundaryType,"reflecting")&&isempty(problem.BoundaryValue)
    problem=mdemat.application.hyperbolic.specularTransportProblem(problem.Velocity,problem.Initial,weights=problem.VelocityWeights);
    velocity=problem.Velocity;weights=problem.VelocityWeights;specular=true;
    if size(velocity,1)~=dimension
        error('mdemat:hyperbolic:VelocityShape','Provide one Cartesian velocity row per spatial dimension.');
    end
else
    error('mdemat:hyperbolic:InvalidProblem','Use advectionProblem or specularTransportProblem to construct model data.');
end
end

function value=specularInitial(initial,X,count,native)
if isnumeric(initial),value=repmat(initial,1,size(X,2));else,value=initial(X);end
if ~isnumeric(value)||~isequal(size(value),[count,size(X,2)])||any(~isfinite(value),'all')
    error('mdemat:hyperbolic:SpecularInitial','Initial(X) must return finite velocity-by-point samples.');
end
value=full(double(value));
if native,value=reshape(value.',1,size(X,2),1,count);end
end

function evolution=unwrapSpecularCheckpoint(record,binding)
if isempty(fieldnames(record)),evolution=record;return;end
expected=sort({'Type';'Version';'Method';'Velocity';'VelocityWeights';'Space';'Evolution'});
if ~isequal(sort(fieldnames(record)),expected)||~isequal(record.Type,"mdemat.specularAdvectionCheckpoint")|| ...
        ~isequal(record.Version,1)||~isequal(record.Method,binding.Method)|| ...
        ~isequal(record.Velocity,binding.Velocity)||~isequal(record.VelocityWeights,binding.VelocityWeights)|| ...
        ~isequaln(record.Space,binding.Space)||~isstruct(record.Evolution)||~isscalar(record.Evolution)
    error('mdemat:hyperbolic:SpecularCheckpoint', ...
        'A reflecting checkpoint must retain the same method, physical velocities, quadrature weights and finite-element space.');
end
evolution=record.Evolution;
end
