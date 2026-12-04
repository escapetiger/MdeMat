classdef LdgDiffusionSolver < handle
    %LDGDIFFUSIONSOLVER LDG elimination with an actual structured time method.
    properties (SetAccess=private)
        Space
        Integrator
        PenaltyType
        Solution = struct()
        Report = struct()
        Status = "READY"
    end
    properties (Access=private)
        Running = false
    end
    methods
        function obj=LdgDiffusionSolver(space,integrator,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                integrator (1,1) mdemat.common.dae.structured.ConstrainedIntegrator
                options.penaltyType (2,2) cell = {'boundary','right';'left',''}
            end
            obj.Space=space;obj.Integrator=integrator;obj.PenaltyType=options.penaltyType;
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
            if obj.Running,error('mdemat:diffusion:Running','The diffusion owner is already running.');end
            obj.Running=true;guard=onCleanup(@()obj.endRun());obj.Status="RUNNING";obj.Solution=struct();obj.Report=struct();
            space=obj.Space;integrator=obj.Integrator;
            try
                tracker = [];
                callback = [];
                if mdemat.utils.analyze.hasProgress(options.runtime)
                    
                    callback = @observe;
                end
                expected = sort({'Type'; 'Diffusivity'; 'Initial'; 'BoundaryType'; 'BoundaryValue'});
                if ~isequal(sort(fieldnames(problem)), expected) || ~isequal(problem.Type, "mdemat.diffusionProblem")
                    error('mdemat:parabolic:InvalidProblem', 'Use diffusionProblem to construct model data.');
                end
                problem = mdemat.application.parabolic.diffusionProblem(problem.Diffusivity, problem.Initial, ...
                    boundaryType=problem.BoundaryType, boundaryValue=problem.BoundaryValue);
                tensor = mdemat.application.parabolic.internal.diffusivityTensor(problem.Diffusivity,space.NDims);
                initial = obj.projectInitial(problem.Initial);
                if size(initial, 2) ~= 1
                    error('mdemat:parabolic:InitialShape', 'Supply one scalar initial field.');
                end
                assemblyClock = tic;
                [linear,source]=obj.prepareSpatialOperator(problem,tensor);
                assemblySeconds = toc(assemblyClock);
                fieldObserver=[];
                if ~isempty(mdemat.common.execution.currentControl())||~isempty(options.observer),fieldObserver=@observeField;end
                try
                    [coefficients, timeReport, history] = mdemat.common.dae.structured.integrateLinear( ...
                        initial, integrator, dt=options.dt, linear=linear, source=source, ...
                        storeHistory=options.storeHistory, maxSteps=options.maxSteps, ...
                        checkpoint=options.checkpoint, callback=callback,observer=fieldObserver);
                catch failure
                    if ~isempty(tracker)
                        if mdemat.common.execution.isStopped(failure),tracker.finish('PARTIAL');
                        else,tracker.finish('FAILED',failure.identifier,failure.message);end
                    end
                    rethrow(failure);
                end
                weights = space.integrationWeights();
                segmentInitial = initial;
                if ~isempty(fieldnames(options.checkpoint)), segmentInitial = reshape(options.checkpoint.State,size(initial)); end
                solution = struct('Type', "mdemat.diffusionSolution", 'U', coefficients, 'Time', timeReport.FinalTime);
                report = struct('Time', timeReport, 'AssemblySeconds', assemblySeconds, ...
                    'InitialMass', weights.'*initial, 'FinalMass', weights.'*coefficients, ...
                    'MassChange', weights.'*(coefficients-initial), 'BoundaryType', problem.BoundaryType, ...
                    'MassScope','Relative to the problem initial field', ...
                    'SegmentInitialMass',weights.'*segmentInitial,'SegmentMassChange',weights.'*(coefficients-segmentInitial));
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
                    rethrow(failure);
                end
                obj.Status="FAILED";obj.Report=struct('Status','FAILED','ErrorIdentifier',failure.identifier,'ErrorMessage',failure.message);rethrow(failure);
            end
            clear guard
            function observeField(event,payload)
                if isempty(payload),return;end
                value=struct('Type',"mdemat.diffusionSolution",'Space',space,'U',payload,'Time',event.Time);
                control=mdemat.common.execution.currentControl();
                if ~isempty(control)&&strcmp(event.Kind,'prepared')
                    control.addVisualization('InterpolationPolicy',"linearSamples");
                    control.prepareObservation(value,event);
                elseif ~isempty(control),control.replaceSnapshot(value,event);end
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
        function initial=projectInitial(obj,value),initial=obj.Space.fit(value);end
        function [linear,source]=prepareSpatialOperator(obj,problem,tensor)
            assembly=obj.createAssembly(problem.BoundaryType);
            linear=obj.assembleDiffusion(assembly,tensor);source=[];
            if problem.BoundaryType=="dirichlet"
                source=struct('timeFunction',@(t)assembly.assembleVector(tensor, ...
                    @(x)mdemat.application.internal.boundaryValues(problem.BoundaryValue,x,t)));
            end
        end
        function assembly=createAssembly(obj,boundaryType)
            assembly=mdemat.custom.dg.EllipticAssembly(obj.Space,char(boundaryType),obj.PenaltyType);
        end
        function matrix=assembleDiffusion(~,assembly,tensor),matrix=assembly.assembleMatrix(tensor);end
        function reporter=createRuntimeReporter(~,settings,varargin)
            reporter=mdemat.custom.execution.runtimeReport(settings,varargin{:});
        end
    end
    methods (Access=private)
        function endRun(obj),obj.Running=false;end
    end
end
