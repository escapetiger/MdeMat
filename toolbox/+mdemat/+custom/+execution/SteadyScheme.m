classdef SteadyScheme < mdemat.custom.execution.Scheme
    %STEADYSCHEME Solve once, with optional explicitly sampled observations.
    methods
        function obj = SteadyScheme(varargin)
            obj@mdemat.custom.execution.Scheme(varargin{:});
            obj.completeConstruction('mdemat.custom.execution.SteadyScheme');
        end

        function [state, report] = run(obj, state)
            arguments
                obj mdemat.custom.execution.SteadyScheme
                state mdemat.custom.execution.SpatialState
            end
            runGuard = obj.executionScope(); %#ok<NASGU>
            obj.prepareObservers(false);
            control=mdemat.common.execution.currentControl();session=obj.getObserver('visualizer');
            if ~isempty(control)&&~isempty(session),control.addVisualization('Solution',session);end
            timer = obj.getObserver('timer'); timer.reset();
            tracker = obj.runtimeReporter(obj.Observation.Runtime);
            try
                algorithm=struct('Prepare',@prepare,'Solve',@solveNumerics,'Finish',@finishNumerics);
                % The common driver owns the numerical lifecycle; these
                % closures retain the old owner's assembly/observer policy.
                state=mdemat.common.execution.solve(state,algorithm);
                report = completeRun(obj,tracker,timer,state,'COMPLETED');
            catch failure
                if mdemat.common.execution.isStopped(failure)
                    report=completeRun(obj,tracker,timer,state,'PARTIAL');
                    control=mdemat.common.execution.currentControl();
                    if ~isempty(control),control.recordProcess(report,state);end
                else
                    completeRun(obj,tracker,timer,state,'FAILED',failure);
                end
                rethrow(failure);
            end

            function prepared=prepare(input)
                tracker.phase('Initialization',true);
                before=obj.captureAcceptedStep(input);
                try,prepared=obj.initialize(input);
                catch failure,obj.restoreAcceptedStep(input,before);rethrow(failure);end
            end
            function [value,inner]=solveNumerics(~,prepared)
                tracker.phase('Integration',true);
                before=obj.captureAcceptedStep(prepared);
                try
                    value=timed(timer,'Integration',@()obj.step(prepared));obj.validateAcceptedStep(value);
                catch failure,obj.restoreAcceptedStep(prepared,before);rethrow(failure);end
                tracker.accepted(1,[]);inner=struct();
            end
            function [value,inner]=finishNumerics(~,value,~,inner)
                tracker.phase('Visualization');
                timed(timer,'Visualization',@()obj.plot(value));
                tracker.phase('Finalization');value=obj.finalize(value);
            end
        end
        function [state,tables,report] = converge(obj,state)
            [state,tables,report]=mdemat.custom.execution.runConvergence(obj,state,@(value) obj.runStudyLevel(value));
        end
        function fields = samplePlotFields(obj,state,plan)
            fields=mdemat.common.fem.sampleFields( ...
                state.XDisc,state.Dofs,obj.Observation.Plot.Components,plan);
        end
        function fields = samplePlotReferences(obj,state,plan,time)
            fields=mdemat.custom.execution.plotReferenceFields(state.XDisc, ...
                obj.Observation.Plot.Exacts,obj.Observation.Plot.Components,plan,time);
        end
    end
    methods (Access = protected)
        function keys=nonModelConfigurationKeys(obj)
            keys=[nonModelConfigurationKeys@mdemat.custom.execution.Scheme(obj),{'saveAsRef'}];
        end

        function obj = setup(obj)
            setup@mdemat.custom.execution.Scheme(obj);
            mdemat.custom.execution.defineStudyInputs(obj,'spatial');
        end
        function obj = plot(obj,state)
            options=obj.Observation.Plot;
            if isempty(options.Modes)||isempty(options.PointsPerDimension)|| ...
                    any(options.PointsPerDimension<=0),return;end
            session=obj.getObserver('visualizer');
            if isempty(session)||~isvalid(session)||session.Status=="finalized",return;end
            datasets=mdemat.custom.execution.sampleObservation(obj,state,[]);
            if ~isempty(session)&&session.Status~="finalized"
                obj.bindGeneratedLayouts(session,configurePlotLayouts(obj,datasets));
            end
            if ~isempty(session)&&session.IsEnabled,session.render(datasets,title=options.Title);end
        end
    end
end
function output = timed(timer,name,operation)
[~,interval]=timer.start(record=name);
guard=onCleanup(@()timer.cancel(interval));
output=operation();timer.stop(interval=interval);
end
