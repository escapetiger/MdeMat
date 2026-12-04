classdef (Abstract) SeparableIntegrator < handle
    %SEPARABLEODEINTEGRATOR Ordered composition of concrete flow integrators.
    %   Factors is a read-only row cell of integrators. Each factor owns its
    %   own method history and ordinary Time value; the composition owns the
    %   accepted macro clock. Effective Strang half-steps change formulas,
    %   never accepted macro timestamps. No general factor-container base is
    %   involved in the composition of the numerical flow maps.

    properties (SetAccess = private)
        Factors
        Time
        AcceptedStepSizes
    end

    properties (Constant)
        NSteps = 1 % A composition exposes one accepted macro history
    end

    properties (Access = private)
        Running = false
        RuntimeBusy = false
        EvaluationStart = []
    end

    properties (Dependent)
        NFactors
        U0
        StepSize
        IsFinished
    end

    methods
        function obj = SeparableIntegrator(options)
            arguments
                options.factors = {}
            end
            factors = options.factors;
            if isobject(factors), factors = num2cell(factors); end
            if ~iscell(factors) || isempty(factors) || ~isvector(factors)
                error('mdemat:ode:InvalidFactors', 'Provide a nonempty vector of concrete flow integrators.');
            end
            factors = reshape(factors, 1, []);
            workspace=true;
            for index=1:numel(factors)
                factor=factors{index};
                callback=isstruct(factor)&&isscalar(factor)&& ...
                    (isfield(factor,'Advance')||isfield(factor,'ApplySubflow'));
                actual=isobject(factor)&&isscalar(factor)&&ismethod(factor,'applySubflow');
                if ~callback&&~actual
                    error('mdemat:ode:InvalidFactors','Each factor must implement an actual subflow action.');
                end
                workspace=workspace&&isobject(factor)&&isprop(factor,'Time')&& ...
                    isstruct(factor.Time)&&isprop(factor,'U0')&&ismethod(factor,'add');
            end
            collectFactorTree(factors);
            obj.Factors=factors;
            if workspace
                for index=2:numel(factors)
                    if ~isequal(factors{index}.Time,factors{1}.Time)
                        error('mdemat:ode:InvalidFactors','Factor clocks must agree at construction.');
                    end
                end
                obj.Time=factors{1}.Time;
                obj.AcceptedStepSizes=factors{1}.AcceptedStepSizes(1);
            else
                % Candidate-only flow composition has no second accepted clock.
                % execution.evolve, or its actual caller, owns macro acceptance.
                obj.Time=[];obj.AcceptedStepSizes=0;
            end
        end

        function count = get.NFactors(obj)
            count = numel(obj.Factors);
        end

        function history = get.U0(obj)
            obj.requireAcceptedWorkspace();
            history = obj.Factors{1}.U0;
        end

        function step = get.StepSize(obj)
            obj.requireAcceptedWorkspace();
            step = obj.Time.Next-obj.Time.Now;
        end

        function finished = get.IsFinished(obj)
            obj.requireAcceptedWorkspace();
            finished = obj.Time.Now >= obj.Time.Final;
        end

        function obj = setTimeStep(obj, options)
            %SETTIMESTEP Prepare a common macro endpoint for all factors.
            %   CFL startup restrictions are first evaluated by each method;
            %   their smallest admissible increment defines the macro step.
            arguments
                obj mdemat.common.splitting.SeparableIntegrator
                options.dt (1, :) double {mustBeReal, mustBePositive, mustBeFinite} = []
                options.h (1, :) double {mustBeReal, mustBePositive, mustBeFinite} = []
                options.C (1, 1) double {mustBeReal, mustBePositive, mustBeFinite} = 1
                options.p (1, 1) double {mustBeReal, mustBePositive, mustBeFinite} = 1
            end
            if (~isempty(options.dt) && ~isscalar(options.dt)) || ...
                    (~isempty(options.h) && ~isscalar(options.h)) || ...
                    (isempty(options.dt) == isempty(options.h))
                error('mdemat:common:ode:OdeIntegrator:InvalidInput', 'Specify exactly one scalar dt or h.');
            end
            obj.requireIdle();obj.requireAcceptedWorkspace();
            args = namedargs2cell(options);
            steps = zeros(1, obj.NFactors);
            for index = 1:obj.NFactors
                factor = obj.Factors{index};
                if factor.Time.Now ~= obj.Time.Now
                    error('mdemat:ode:FactorClockMismatch', 'Factor and macro accepted times differ.');
                end
                factor.setTimeStep(args{:});
                steps(index) = factor.StepSize;
            end
            prepared = mdemat.common.execution.prepareTime(obj.Time, min(steps));
            for index = 1:obj.NFactors
                obj.Factors{index}.setTimeStep(dt=prepared.Next-prepared.Now);
            end
            obj.Time = prepared;
        end

        function obj = reset(obj, options)
            arguments
                obj mdemat.common.splitting.SeparableIntegrator
                options.i = []
                options.linOpts struct = struct()
            end
            obj.requireIdle();obj.requireAcceptedWorkspace();
            for index = obj.factorIndices(options.i)
                obj.Factors{index}.reset(linOpts=options.linOpts);
            end
            if isempty(options.i)
                obj.Time = mdemat.common.execution.timeData(obj.Time.Final, initial=obj.Time.Initial);
                obj.AcceptedStepSizes = 0;
                obj.EvaluationStart = [];
            end
        end

        function obj = update(obj, value, options)
            arguments
                obj mdemat.common.splitting.SeparableIntegrator
                value {mustBeNumeric}
                options.i = []
            end
            obj.requireIdle();obj.requireAcceptedWorkspace();
            for index = obj.factorIndices(options.i)
                obj.Factors{index}.update(value);
            end
        end

        function obj = add(obj, value, options)
            arguments
                obj mdemat.common.splitting.SeparableIntegrator
                value {mustBeNumeric}
                options.i = []
            end
            obj.requireIdle();obj.requireAcceptedWorkspace();
            for index = obj.factorIndices(options.i)
                obj.Factors{index}.add(value);
            end
        end

        function obj = advance(obj, options)
            %ADVANCE Commit only after a complete successful macro solve.
            arguments
                obj mdemat.common.splitting.SeparableIntegrator
                options.i = []
            end
            obj.requireIdle();
            selected = obj.factorIndices(options.i);
            if isempty(options.i)
                committed = mdemat.common.execution.commitTime(obj.Time);
                tree = collectFactorTree(obj.Factors);
                for index = 1:numel(tree)
                    if ~isequal(tree{index}.Time, obj.Time)
                        error('mdemat:ode:FactorClockMismatch', 'All descendant clocks must match the prepared macro boundary.');
                    end
                    mdemat.common.execution.commitTime(tree{index}.Time);
                end
                accepted = obj.StepSize;
            end
            for index = selected
                obj.Factors{index}.advance();
            end
            if isempty(options.i)
                obj.Time = committed;
                obj.AcceptedStepSizes = accepted;
            end
        end

        function value = factorStep(obj, index, options)
            %FACTORSTEP Apply a formula substep without committing a clock.
            %   A custom fn(factor,options) receives the actual factor and
            %   effective dt and plain startTime/endTime, including a Strang half-step.
            arguments
                obj mdemat.common.splitting.SeparableIntegrator
                index (1, 1) double {mustBeInteger, mustBePositive, mustBeFinite}
                options.L = []
                options.F = []
                options.S = []
                options.M = []
                options.P = []
                options.A = []
                options.B = []
                options.C = []
                options.dt = []
                options.fn = []
                options.startTime = [] % Actual subflow callback epoch
            end
            obj.factorIndices(index);
            factor = obj.Factors{index};
            start = options.startTime;
            if isempty(start), start = obj.evaluationTime(); end
            stageGuard = factor.useStageTime(start); %#ok<NASGU>
            if isa(options.fn, 'function_handle')
                if isempty(options.dt), options.dt = obj.StepSize; end
                options.startTime = start;
                options.endTime = start+options.dt;
                value = options.fn(factor, options);
                return;
            end
            if isprop(factor,'NSteps') && factor.NSteps > 1
                error('mdemat:ode:UnsupportedSplitFactor', ...
                    'A multistep workspace is not a certified one-step flow. Supply an explicit custom flow or use unsplit BDF.');
            end
            if ~isempty(options.fn) && ~ismethod(factor,'composeCandidate')
                error('mdemat:ode:InvalidStepFunction', 'A custom factor flow must be a function handle.');
            end
            options = rmfield(options, 'startTime');
            if isempty(options.P) && isempty(options.A) && isempty(options.B) && isempty(options.C)
                options = rmfield(options, {'P', 'A', 'B', 'C'});
            end
            args = namedargs2cell(options);
            value = factor.step(args{:});
        end
    end

    methods (Hidden, Sealed)
        function workspace=captureWorkspace(obj)
            %CAPTUREWORKSPACE Actual factor-tree rollback, not a file record.
            obj.requireIdle();obj.RuntimeBusy=true;
            runtimeGuard=onCleanup(@()obj.endRuntimeWorkspace()); %#ok<NASGU>
            frames=cell(size(obj.Factors));
            for k=1:obj.NFactors
                factor=obj.Factors{k};
                % ismethod excludes Hidden APIs in MATLAB. These two known
                % numerical families own a sealed runtime protocol directly.
                known=isa(factor,'mdemat.common.dae.structured.ConstrainedIntegrator')|| ...
                    isa(factor,'mdemat.common.splitting.SeparableIntegrator');
                if known||(isobject(factor)&&ismethod(factor,'captureWorkspace')&&ismethod(factor,'restoreWorkspace'))
                    frames{k}=struct('Kind','method','Owner',factor,'Workspace',factor.captureWorkspace());
                elseif isstruct(factor)
                    % Callback records are borrowed values. Their external
                    % callback side effects are outside numerical rollback.
                    frames{k}=struct('Kind','callback','Value',factor);
                else
                    error('mdemat:ode:RuntimeWorkspace','An actual mutable factor must own its runtime capture/restore.');
                end
            end
            values=struct('Time',obj.Time,'AcceptedStepSizes',obj.AcceptedStepSizes,'EvaluationStart',obj.EvaluationStart);
            workspace=struct('Format','mdemat.splitRuntimeWorkspace','Version',1, ...
                'Owner',obj,'Class',class(obj),'Values',values,'Factors',{frames},'Method',obj.captureMethodWorkspace());
        end
        function restoreWorkspace(obj,workspace)
            %RESTOREWORKSPACE Validate all owners before touching a factor.
            % A later factor failure restores every already touched factor,
            % including its concrete linear caches, to the restore-call input.
            obj.requireIdle();obj.validateRuntimeWorkspace(workspace);
            before=obj.captureWorkspace();obj.RuntimeBusy=true;
            runtimeGuard=onCleanup(@()obj.endRuntimeWorkspace()); %#ok<NASGU>
            try
                obj.applyRuntimeWorkspace(workspace);
            catch failure
                obj.applyRuntimeWorkspace(before);rethrow(failure)
            end
        end
    end

    methods (Hidden)
        function guard = useStageTime(obj, start)
            if ~isnumeric(start) || ~isscalar(start) || ~isreal(start) || ~isfinite(start) || ...
                    start < obj.Time.Now || start > obj.Time.Final
                error('mdemat:ode:InvalidStageTime', 'Subflow epoch lies outside the accepted interval.');
            end
            previous = obj.EvaluationStart;
            obj.EvaluationStart = start;
            guard = onCleanup(@() obj.restoreEvaluationStart(previous));
        end

        function guard = preserveHistory(obj)
            %PRESERVEHISTORY Restore temporary numerical inputs on every exit.
            tree = collectFactorTree(obj.Factors);
            leaves=tree(cellfun(@(factor)isprop(factor,'U0')&&isprop(factor,'MLhs'),tree));
            histories=cellfun(@captureFactor,leaves,UniformOutput=false);
            guard = onCleanup(@() restoreFactorHistories(leaves, histories));
        end

        function restoreTime(obj, time, accepted)
            mdemat.common.execution.validateTimeValue(time);
            if ~isnumeric(accepted) || ~isscalar(accepted) || ~isreal(accepted) || ...
                    ~isfinite(accepted) || accepted < 0
                error('mdemat:ode:InvalidCheckpoint', 'Invalid accepted macro increment.');
            end
            obj.Time = time;
            obj.AcceptedStepSizes = accepted;
        end
    end

    methods (Access = private)
        function requireAcceptedWorkspace(obj)
            if isempty(obj.Time)
                error('mdemat:splitting:NoAcceptedWorkspace', ...
                    'Candidate-only compositions have no accepted clock or history; use applySubflow.');
            end
        end

        function endRuntimeWorkspace(obj),obj.RuntimeBusy=false;end
        function validateRuntimeWorkspace(obj,workspace)
            names={'Format','Version','Owner','Class','Values','Factors','Method'};
            if ~isstruct(workspace)||~isscalar(workspace)|| ...
                    ~isequal(sort(fieldnames(workspace)),sort(names(:)))|| ...
                    ~isequal(workspace.Format,'mdemat.splitRuntimeWorkspace')||~isequal(workspace.Version,1)|| ...
                    ~isa(workspace.Owner,'mdemat.common.splitting.SeparableIntegrator')|| ...
                    ~isscalar(workspace.Owner)||~isvalid(workspace.Owner)||workspace.Owner~=obj|| ...
                    ~strcmp(workspace.Class,class(obj))
                error('mdemat:ode:RuntimeWorkspace','Use the workspace of this exact composition owner.');
            end
            value=workspace.Values;names={'Time','AcceptedStepSizes','EvaluationStart'};
            if ~isstruct(value)||~isscalar(value)||~isequal(sort(fieldnames(value)),sort(names(:)))|| ...
                    ~isnumeric(value.AcceptedStepSizes)||~isscalar(value.AcceptedStepSizes)|| ...
                    ~isreal(value.AcceptedStepSizes)||~isfinite(value.AcceptedStepSizes)||value.AcceptedStepSizes<0|| ...
                    ~(isempty(value.EvaluationStart)||(isnumeric(value.EvaluationStart)&&isscalar(value.EvaluationStart)&& ...
                    isreal(value.EvaluationStart)&&isfinite(value.EvaluationStart)))|| ...
                    ~iscell(workspace.Factors)||~isequal(size(workspace.Factors),size(obj.Factors))
                error('mdemat:ode:RuntimeWorkspace','Invalid declared composition workspace.');
            end
            if ~isempty(value.Time),mdemat.common.execution.validateTimeValue(value.Time);end
            for k=1:obj.NFactors
                frame=workspace.Factors{k};factor=obj.Factors{k};
                if ~isstruct(frame)||~isscalar(frame)||~isfield(frame,'Kind')
                    error('mdemat:ode:RuntimeWorkspace','Invalid factor workspace envelope.');
                end
                if strcmp(frame.Kind,'method')
                    names={'Kind','Owner','Workspace'};
                    if ~isequal(sort(fieldnames(frame)),sort(names(:)))|| ...
                            ~isa(frame.Owner,'handle')||~isscalar(frame.Owner)||~isvalid(frame.Owner)|| ...
                            ~isa(factor,'handle')||frame.Owner~=factor||~strcmp(class(frame.Owner),class(factor))
                        error('mdemat:ode:RuntimeWorkspace','A saved factor belongs to another actual owner.');
                    end
                elseif strcmp(frame.Kind,'callback')
                    if ~isfield(frame,'Value')||~isstruct(factor)||~isequaln(frame.Value,factor)
                        error('mdemat:ode:RuntimeWorkspace','A borrowed callback factor changed.');
                    end
                else
                    error('mdemat:ode:RuntimeWorkspace','Unknown factor workspace kind.');
                end
            end
        end
        function applyRuntimeWorkspace(obj,workspace)
            obj.restoreMethodWorkspace(workspace.Method);
            for k=1:obj.NFactors
                frame=workspace.Factors{k};
                if strcmp(frame.Kind,'method'),obj.Factors{k}.restoreWorkspace(frame.Workspace);end
            end
            obj.Time=workspace.Values.Time;obj.AcceptedStepSizes=workspace.Values.AcceptedStepSizes;
            obj.EvaluationStart=workspace.Values.EvaluationStart;
        end
        function requireIdle(obj)
            if obj.Running||obj.RuntimeBusy,error('mdemat:ode:RunInProgress','A running composition cannot be reentered or mutated.');end
        end
        function endRun(obj)
            obj.Running=false;
        end
        function restoreEvaluationStart(obj, previous)
            obj.EvaluationStart = previous;
        end

        function selected = factorIndices(obj, index)
            if isempty(index), selected = 1:obj.NFactors; return; end
            if ~isnumeric(index) || ~isscalar(index) || ~isreal(index) || ~isfinite(index) || ...
                    index ~= fix(index) || index < 1 || index > obj.NFactors
                error('mdemat:ode:InvalidFactorIndex', 'Factor index is out of range.');
            end
            selected = index;
        end
    end

    methods (Static)
        function entry = getEntry(index, values)
            if isempty(values), entry = [];
            elseif iscell(values), entry = values{index};
            else, entry = values;
            end
        end
    end

    methods (Access = protected)
        function step = effectiveStep(obj, override)
            if isempty(override), step = obj.StepSize; else, step = override; end
            start = obj.evaluationTime();
            if ~isnumeric(step) || ~isscalar(step) || ~isreal(step) || ~isfinite(step) || ...
                    step <= 0 || start >= obj.Time.Final || start+step > obj.Time.Final || ...
                    (isempty(obj.EvaluationStart) && start+step <= start)
                error('mdemat:ode:InvalidStepSize', 'A split formula requires a finite positive substep.');
            end
        end

        function time = evaluationTime(obj)
            if isempty(obj.EvaluationStart), time = obj.Time.Now;
            else, time = obj.EvaluationStart;
            end
        end
    end

    methods
        function identity=methodIdentity(obj)
            identity=struct('Class',class(obj),'Version',1,'Parameters',obj.algorithmParameters());
        end
        function record=snapshot(obj)
            record=mdemat.common.splitting.snapshotIntegrator(obj);
        end
        function obj=restore(obj,record)
            obj.requireIdle();
            mdemat.common.splitting.restoreIntegrator(record,prototype=obj);
        end
        function [candidate,work,info]=applySubflow(obj,problem,state,time,stepSize,work)
            if nargin<6,work=[];end
            [candidate,work,info]=obj.composeCandidate(problem,state,time,stepSize,work);
        end
        function saved=captureSubflow(obj,work)
            % Strip disposable factor caches using each actual owner's codec.
            if ~iscell(work)||~isequal(size(work),size(obj.Factors))
                error('mdemat:execution:FlowMemory','Subflow memory must match the factor tree.');
            end
            saved=cell(size(work));
            for k=1:numel(work)
                factor=obj.Factors{k};
                if isobject(factor)&&ismethod(factor,'captureSubflow')
                    saved{k}=factor.captureSubflow(work{k});
                elseif isstruct(factor)&&isfield(factor,'Capture')
                    saved{k}=factor.Capture(work{k});
                elseif plainMemory(work{k})
                    saved{k}=work{k};
                else
                    error('mdemat:execution:UnsafeFlowMemory','The actual factor must capture independent numerical memory.');
                end
            end
        end
        function [candidate,work,info]=composeCandidate(obj,problem,state,time,stepSize,work)
            % Actual numerical composition, independent of the resource backend.
            obj.requireIdle();obj.Running=true;guard=onCleanup(@()obj.endRun());
            validateattributes(time,{'double'},{'real','finite','scalar'});
            validateattributes(stepSize,{'double'},{'real','finite','positive','scalar'});
            if nargin<6||isempty(work),work=cell(size(obj.Factors));end
            if ~iscell(work)||~isequal(size(work),size(obj.Factors))
                error('mdemat:execution:FlowMemory','Prepare ordered factor memory before stepping.');
            end
            original=work;candidate=state;reports=cell(0,1);
            [indices,starts,steps]=obj.substeps(time,stepSize);
            transactional=all(cellfun(@factorRejectable,obj.Factors));
            for k=1:numel(indices)
                id=indices(k);
                [trial,memory,sub]=obj.applyFactor(id,problem,candidate,starts(k),steps(k),work{id});
                if ~isstruct(sub)||~isscalar(sub)||~isfield(sub,'Accepted')|| ...
                        ~islogical(sub.Accepted)||~isscalar(sub.Accepted)
                    error('mdemat:execution:InvalidStepInfo','A subflow must report logical Accepted.');
                end
                if ~sub.Accepted
                    if ~transactional,error('mdemat:execution:RejectedSubflow','An accepted-only composition cannot reject an internal flow.');end
                    if ~isfield(sub,'NextStepSize')||~isnumeric(sub.NextStepSize)|| ...
                            ~isreal(sub.NextStepSize)||~isscalar(sub.NextStepSize)|| ...
                            ~isfinite(sub.NextStepSize)||sub.NextStepSize<=0||sub.NextStepSize>=steps(k)
                        error('mdemat:execution:InvalidRetry','A rejected subflow must propose a smaller positive step.');
                    end
                    candidate=state;work=original;
                    info=struct('Accepted',false,'NextStepSize',min(stepSize/2,sub.NextStepSize*stepSize/steps(k)));return;
                end
                candidate=trial;work{id}=memory;
                if isfield(sub,'InnerReport'),reports{end+1,1}=sub.InnerReport;end
            end
            info=struct('Accepted',true,'InnerReport',struct('Algorithm',obj.methodIdentity(),'Factors',{reports}));
        end
        function value=step(obj,options)
            % Product/augmented workspace entry; the same substeps define order.
            arguments
                obj
                options.L = {}
                options.F = {}
                options.S = {}
                options.M = {}
                options.P = {}
                options.A = {}
                options.B = {}
                options.C = {}
                options.fn = {}
                options.dt = []
            end
            if isempty(obj.Time)
                error('mdemat:ode:FactorClockMismatch','Use applySubflow for candidate-only factors.');
            end
            obj.requireIdle();obj.Running=true;runGuard=onCleanup(@()obj.endRun());
            guard=obj.preserveHistory();
            h=obj.effectiveStep(options.dt);[indices,starts,steps]=obj.substeps(obj.evaluationTime(),h);
            for k=1:numel(indices)
                id=indices(k);equation=rmfield(options,'dt');
                for name=fieldnames(equation).',equation.(name{1})=obj.getEntry(id,equation.(name{1}));end
                equation.dt=steps(k);equation.startTime=starts(k);args=namedargs2cell(equation);
                value=obj.factorStep(id,args{:});
                if k<numel(indices),obj.Factors{indices(k+1)}.add(value);end
            end
        end
    end
    methods (Access=protected)
        function workspace=captureMethodWorkspace(~),workspace=struct();end
        function restoreMethodWorkspace(~,workspace)
            if ~isstruct(workspace)||~isscalar(workspace)||~isempty(fieldnames(workspace))
                error('mdemat:ode:RuntimeWorkspace','A derived composition must restore its declared runtime fields.');
            end
        end
        function parameters=algorithmParameters(~)
            parameters=struct();
        end
        function [value,work,info]=applyFactor(obj,index,problem,value,time,stepSize,work)
            factor=obj.Factors{index};
            if isstruct(factor)
                if isfield(factor,'ApplySubflow')
                    [value,work,info]=factor.ApplySubflow(problem,value,time,stepSize,work);
                else
                    last=time+stepSize;
                    if last<=time
                        error('mdemat:execution:NoTimeProgress','An interval-only factor cannot express this positive formula substep.');
                    end
                    [value,work,info]=factor.Advance(problem,value,[time,last],work);
                end
            else
                if isprop(factor,'NSteps')&&factor.NSteps>1
                    error('mdemat:ode:UnsupportedSplitFactor','A multistep method cannot restart as a one-step flow.');
                end
                if ismethod(factor,'configuration')
                    definition=factor.configuration();
                    if isfield(definition,'Method')&&definition.Method.Steps>1
                        error('mdemat:ode:UnsupportedSplitFactor','A multistep method cannot restart as a one-step flow.');
                    end
                end
                equation=problem;
                if iscell(problem),equation=problem{index};end
                if isprop(factor,'MLhs')&&isprop(factor,'U0')
                    % Product/augmented factors have their own equation grammar.
                    if ~isstruct(equation)||~isscalar(equation)
                        error('mdemat:ode:InvalidProblem','A product-mass subflow requires its named equation terms.');
                    end
                    args=namedargs2cell(equation);
                    [value,info]=factor.applySubflow(value,time,stepSize,args{:});
                else
                    [value,work,info]=factor.applySubflow(equation,value,time,stepSize,work);
                end
            end
        end
    end
    methods (Abstract, Access=protected)
        [indices,starts,steps]=substeps(obj,time,stepSize)
    end
end

function tree=collectFactorTree(factors)
tree={};
for index=1:numel(factors),visit(factors{index});end
    function visit(factor)
        if ~isa(factor,'handle'),return;end
        for previous=1:numel(tree)
            if factor==tree{previous}
                error('mdemat:ode:AliasedFactors','Every descendant must own a distinct integrator.');
            end
        end
        tree{end+1}=factor;
        if ismethod(factor,'composeCandidate')
            for child=1:factor.NFactors,visit(factor.Factors{child});end
        end
    end
end
function value=captureFactor(factor)
value=factor.captureWorkspace();
end
function restoreFactorHistories(factors,histories)
for index=1:numel(factors)
    factor=factors{index};record=histories{index};
    live=factor.captureWorkspace();
    % Keep actual stage factors/configuration, restore only the borrowed history.
    for name=["U0","MLhs","MRhs","SolveReports"]
        live.Values.(name)=record.Values.(name);
    end
    factor.restoreWorkspace(live);
end
end
function yes=factorRejectable(factor)
yes=isstruct(factor)&&isfield(factor,'SupportsRejection')&&factor.SupportsRejection&& ...
    (~isfield(factor,'Mutable')||~factor.Mutable);
end
function yes=plainMemory(value)
if isnumeric(value)||islogical(value)||ischar(value)||isstring(value),yes=true;
elseif iscell(value),yes=all(cellfun(@plainMemory,value),'all');
elseif isstruct(value),yes=all(cellfun(@plainMemory,struct2cell(value)),'all');
else,yes=false;end
end
