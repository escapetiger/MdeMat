classdef (Abstract) LowRankIntegrator < handle
    %LOWRANKINTEGRATOR Own accepted factor state, clock and rank diagnostics.
    %   Concrete KslIntegrator and EulerRetractionIntegrator implement their
    %   actual mathematical steps. Compression and moment-correction bounds
    %   are not time-error estimates. No dense phase-space matrix is formed.
    %   initialize(rhs,F,t), advance(target), solve(rhs,F,[t0,tf],dt=h).
    properties (SetAccess=private)
        Method (1,1) string
        State = []
        Time = []
        InitialTime = []
        AcceptedSteps (1,1) double = 0
        Status (1,1) string = "UNINITIALIZED"
        Report (1,1) struct = struct()
    end
    properties (Access=private)
        Rhs = []
        ModelIdentity (1,1) struct = struct()
        Diagnostics (1,1) struct = struct()
        Running (1,1) logical = false
    end
    properties (Access=protected)
        AlgorithmVersion (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 1
    end
    methods
        function obj=LowRankIntegrator(method)
            % Concrete subclasses supply the mathematical method identity.
            obj.Method=method;
        end

        function initialize(obj,rhs,initial,time,options)
            arguments
                obj
                rhs (1,1) function_handle
                initial (1,1) mdemat.data.lowrank.MatrixFactors
                time (1,1) double {mustBeReal,mustBeFinite}
                options.modelIdentity (1,1) struct = struct()
            end
            obj.requireIdle();obj.validateField(initial);
            if ~plainIdentity(options.modelIdentity)
                error('mdemat:lowrank:InvalidIdentity','Model identity must be ordinary numeric/text data, without resources or code.');
            end
            candidate=obj.prepareInitial(initial);
            diagnostics=obj.initialDiagnostics(candidate,time);
            obj.State=candidate;obj.Rhs=rhs;obj.Time=time;obj.InitialTime=time;
            obj.ModelIdentity=options.modelIdentity;obj.Diagnostics=diagnostics;
            obj.AcceptedSteps=0;obj.Report=struct();obj.Status="READY";
        end

        function [field,report]=advance(obj,target)
            obj.requireIdle();obj.requireInitialized();obj.Running=true;
            guard=onCleanup(@()obj.endRun());
            try
                [field,report]=obj.advanceAccepted(target);
                obj.Status="READY";
            catch failure
                obj.Status="FAILED";
                obj.Report=struct('Status','FAILED','Error', ...
                    struct('Identifier',failure.identifier,'Message',failure.message),'FinalTime',obj.Time);
                rethrow(failure);
            end
            clear guard
        end

        function [field,report,continuation]=solve(obj,rhs,initial,interval,options)
            arguments
                obj
                rhs (1,1) function_handle
                initial (1,1) mdemat.data.lowrank.MatrixFactors
                interval (1,2) double {mustBeReal,mustBeFinite}
                options.dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
                options.maxSteps (1,1) double = Inf
                options.observer = []
                options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
                options.checkpoint = []
                options.continuation (1,1) struct = struct()
                options.modelIdentity (1,1) struct = struct()
            end
            obj.requireIdle();obj.reset();
            try
                validateStepLimit(options.maxSteps);
                if interval(2)<interval(1),error('mdemat:ode:TimeInterval','Time interval must be ordered.');end
                obj.initialize(rhs,initial,interval(1),modelIdentity=options.modelIdentity);
                obj.Running=true;guard=onCleanup(@()obj.endRun());
                model=obj.modelSignature(initial);method=obj.methodSignature(initial);
                options.continuation=obj.bindLegacyContinuation(options.continuation,initial);
                stepper=struct('Advance',@advanceStep,'Prepare',@prepare, ...
                    'DelegatedClock',@(~)obj.Time,'StateValueSafe',true,'WorkValueSafe',true);
                [field,execution,continuation]=mdemat.common.execution.evolve([],obj.State,interval,stepper, ...
                    stepSize=options.dt,maxAcceptedSteps=options.maxSteps,observer=options.observer, ...
                    runtime=options.runtime,checkpoint=options.checkpoint,continuation=options.continuation, ...
                    modelIdentity=model,methodIdentity=method);
                obj.Status=string(execution.Status);report=obj.summary(execution);obj.Report=report;
            catch failure
                if mdemat.common.execution.isStopped(failure)
                    obj.Status="PARTIAL";control=mdemat.common.execution.currentControl();
                    if ~isempty(control)&&~isempty(control.ProcessReports)
                        obj.Report=obj.summary(control.ProcessReports{end});
                    end
                    rethrow(failure);
                end
                obj.Status="FAILED";
                obj.Report=struct('Status','FAILED','Error', ...
                    struct('Identifier',failure.identifier,'Message',failure.message),'FinalTime',obj.Time);
                rethrow(failure);
            end
            clear guard
            function work=prepare(~,accepted,time,~)
                obj.validateField(accepted);
                obj.validateContinuation(accepted,initial);
                obj.State=accepted;obj.Time=time;
                obj.Diagnostics=obj.initialDiagnostics(accepted,time);
                if ~isempty(fieldnames(options.continuation))
                    obj.AcceptedSteps=options.continuation.AcceptedIndex;
                end
                work=[];
            end
            function [candidate,work,info]=advanceStep(~,~,span,work)
                if span(1)~=obj.Time,error('mdemat:lowrank:Clock','The driver and factor owner have different accepted epochs.');end
                [candidate,inner]=obj.advanceAccepted(span(2));
                info=struct('Accepted',true,'InnerReport',inner);
            end
        end

        function record=snapshot(obj)
            obj.requireInitialized();
            [left,right]=obj.momentVectors();
            record=struct('Format','mdemat.lowrankIntegrator','Version',2, ...
                'MethodIdentity',obj.methodSignature(obj.State),'ModelIdentity',obj.ModelIdentity, ...
                'State',obj.State.snapshot(),'Time',obj.Time,'InitialTime',obj.InitialTime, ...
                'AcceptedSteps',obj.AcceptedSteps,'LeftMoment',left,'RightMoment',right);
        end

        function restore(obj,rhs,record,options)
            arguments
                obj
                rhs (1,1) function_handle
                record (1,1) struct
                options.modelIdentity (1,1) struct = struct()
            end
            obj.requireIdle();[left,right]=obj.momentVectors();
            record=obj.bindLegacySnapshot(record);fields={'Format','Version','MethodIdentity','ModelIdentity','State', ...
                'Time','InitialTime','AcceptedSteps','LeftMoment','RightMoment'};
            if ~isequal(sort(fieldnames(record)),sort(fields(:)))|| ...
                    ~isequal(record.Format,'mdemat.lowrankIntegrator')||~isequal(record.Version,2)|| ...
                    ~isequaln(record.ModelIdentity,options.modelIdentity)|| ...
                    ~plainIdentity(options.modelIdentity)|| ...
                    ~isequal(record.LeftMoment,left)||~isequal(record.RightMoment,right)
                error('mdemat:lowrank:Snapshot','Factor snapshot schema, model or moment definition differs.');
            end
            candidate=mdemat.data.lowrank.MatrixFactors.fromSnapshot(record.State);
            obj.validateField(candidate);
            obj.validateSnapshot(candidate);
            if ~isequaln(record.MethodIdentity,obj.methodSignature(candidate))
                error('mdemat:lowrank:Snapshot','Factor snapshot numerical method differs.');
            end
            validateattributes(record.Time,{'double'},{'real','finite','scalar'});
            validateattributes(record.InitialTime,{'double'},{'real','finite','scalar','<=',record.Time});
            validateattributes(record.AcceptedSteps,{'double'},{'real','finite','scalar','integer','nonnegative'});
            if record.AcceptedSteps==0&&record.Time~=record.InitialTime|| ...
                    record.AcceptedSteps>0&&record.Time<=record.InitialTime
                error('mdemat:lowrank:Snapshot','Accepted count and elapsed time must describe the same trajectory.');
            end
            diagnostics=obj.initialDiagnostics(candidate,record.Time);
            obj.State=candidate;obj.Rhs=rhs;obj.Time=record.Time;obj.InitialTime=record.InitialTime;
            obj.AcceptedSteps=record.AcceptedSteps;obj.ModelIdentity=record.ModelIdentity;
            obj.Diagnostics=diagnostics;obj.Report=struct();obj.Status="READY";
        end

        function reset(obj)
            obj.requireIdle();obj.State=[];obj.Rhs=[];obj.Time=[];obj.InitialTime=[];
            obj.AcceptedSteps=0;obj.Diagnostics=struct();obj.Report=struct();
            obj.ModelIdentity=struct();obj.Status="UNINITIALIZED";
        end
    end
    methods
        function [candidate,info]=applySubflow(obj,field,rhs,time,stepSize)
            % Pure candidate operation: no accepted state/clock is committed.
            arguments
                obj
                field (1,1) mdemat.data.lowrank.MatrixFactors
                rhs (1,1) function_handle
                time (1,1) double {mustBeReal,mustBeFinite}
                stepSize (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
            end
            obj.validateField(field);
            [candidate,info]=obj.computeStep(field,rhs,time,stepSize);
            obj.validateCandidate(candidate,field);
        end
    end
    methods (Abstract, Access=protected)
        [field,info]=computeStep(obj,field,rhs,time,stepSize)
        value=configurationIdentity(obj,field)
    end
    methods (Access=protected)
        function field=prepareInitial(~,field)
        end
        function validateField(~,field)
            if any(field.Shape<1)
                error('mdemat:lowrank:Shape','Evolution requires nonempty represented axes.');
            end
        end
        function validateSnapshot(~,~)
        end
        function validateContinuation(~,~,~)
        end
        function [left,right]=momentVectors(~)
            left=[];right=[];
        end
        function derivative=evaluateRhs(~,rhs,time,field)
            derivative=rhs(time,field);
            if ~isa(derivative,'mdemat.data.lowrank.MatrixFactors') || ...
                    ~isequal(derivative.Shape,field.Shape) || ~isequal(derivative.Axes,field.Axes) || ...
                    ~isequal(derivative.LeftMetric,field.LeftMetric) || ~isequal(derivative.RightMetric,field.RightMetric)
                error('mdemat:ode:FactorRhs','RHS must return factors on the original axes and metrics.');
            end
        end
        function s=initialDiagnostics(~,field,time)
            s=struct('InitialTime',time,'Times',time,'Ranks',field.Rank);
        end
        function s=appendDiagnostics(obj,field,time,~)
            s=obj.Diagnostics;s.Times=time;s.Ranks=field.Rank;
        end
        function report=summary(obj,execution)
            report=struct('Method','KSL-RK4-substeps','SplittingOrder',1, ...
                'Steps',execution.AcceptedSteps,'Time',obj.Time,'Rank',obj.State.Rank, ...
                'StoredEntries',obj.State.StoredEntries,'Completed',strcmp(execution.Status,'COMPLETED'), ...
                'TimeErrorEstimated',false,'Execution',execution,'ReportScope','current execution segment');
            report.AlgorithmIdentity=obj.methodSignature(obj.State);
        end
        function value=methodSignature(obj,field)
            value=struct('Class',class(obj),'Version',obj.AlgorithmVersion, ...
                'Configuration',obj.configurationIdentity(field));
        end
        function value=modelSignature(obj,field)
            value=struct('Shape',field.Shape,'Axes',field.Axes,'LeftMetric',field.LeftMetric, ...
                'RightMetric',field.RightMetric,'Caller',obj.ModelIdentity);
        end
        function s=diagnosticValues(obj)
            s=obj.Diagnostics;
        end
    end
    methods (Access=private)
        function [field,info]=advanceAccepted(obj,target)
            validateattributes(target,{'double'},{'real','finite','scalar','>',obj.Time});
            [field,info]=obj.applySubflow(obj.State,obj.Rhs,obj.Time,target-obj.Time);
            info.AlgorithmIdentity=obj.methodSignature(field);
            diagnostics=obj.appendDiagnostics(field,target,info);
            % One commit, after every candidate and diagnostic has validated.
            obj.State=field;obj.Time=target;obj.AcceptedSteps=obj.AcceptedSteps+1;
            obj.Report=info;obj.Diagnostics=diagnostics;
        end
        function validateCandidate(~,candidate,previous)
            if ~isa(candidate,'mdemat.data.lowrank.MatrixFactors') || ...
                    ~isequal(candidate.Shape,previous.Shape) || ~isequal(candidate.Axes,previous.Axes) || ...
                    ~isequal(candidate.LeftMetric,previous.LeftMetric) || ~isequal(candidate.RightMetric,previous.RightMetric)
                error('mdemat:lowrank:Candidate','A candidate must preserve the represented axes and fixed metrics.');
            end
        end
        function record=bindLegacySnapshot(obj,record)
            if isfield(record,'Version') && isequal(record.Version,1) && ...
                    isfield(record,'State') && isfield(record,'MethodIdentity') && obj.isBuiltinMethod()
                candidate=mdemat.data.lowrank.MatrixFactors.fromSnapshot(record.State);
                if isequaln(record.MethodIdentity,obj.configurationIdentity(candidate))
                    record.Version=2;record.MethodIdentity=obj.methodSignature(candidate);
                end
            end
        end
        function record=bindLegacyContinuation(obj,record,field)
            if obj.isBuiltinMethod() && isfield(record,'MethodIdentity') && ...
                    isequaln(record.MethodIdentity,obj.configurationIdentity(field))
                record.MethodIdentity=obj.methodSignature(field);
            end
        end
        function yes=isBuiltinMethod(obj)
            yes=any(strcmp(class(obj),{'mdemat.common.lowrank.KslIntegrator', ...
                'mdemat.common.lowrank.EulerRetractionIntegrator'}));
        end
        function requireIdle(obj)
            if obj.Running,error('mdemat:lowrank:ReentrantSolve','An active factor integrator cannot be reentered or reset.');end
        end
        function requireInitialized(obj)
            if isempty(obj.Rhs),error('mdemat:lowrank:Uninitialized','Initialize or restore the factor integrator first.');end
        end
        function endRun(obj)
            obj.Running=false;
        end
    end
end

function yes=plainIdentity(value)
if isnumeric(value)||islogical(value)||ischar(value)||isstring(value)
    yes=true;
elseif iscell(value)
    yes=all(cellfun(@plainIdentity,value),'all');
elseif isstruct(value)
    yes=all(cellfun(@plainIdentity,struct2cell(value)),'all');
else
    yes=false;
end
end
