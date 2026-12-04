function integrator = restoreIntegrator(record, options)
%RESTOREINTEGRATOR Construct a fresh ODE workspace from a completed-step record.
%   Constructors come from an explicit allowlist, never saved class dispatch.
%   The new workspace is fully validated before returning. Accepted solution,
%   BDF/mass histories, step-size history and split-factor phases are retained.
%   Version 2 separates the ordinary Time value from method-owned accepted
%   increments. Legacy v1 timeline queues are converted explicitly. Numerical
%   systems are reassembled and their factorization caches are not persisted.
%   Legacy floating clocks normalize to double. Integer clock metadata must
%   lie within the exact consecutive-double integer range before conversion;
%   numerical solution/mass payload types are retained.
arguments
    record (1, 1) struct
    options.prototype = []
end
before=[];
try
    if ~plainTree(record), invalid('ODE checkpoint descriptions must contain plain values.'); end
    if isfield(record, 'schemaVersion') && isequal(record.schemaVersion, 1)
        record = convertV1(record);
    end
    legacy=isequal(record.schemaVersion,2);
    if legacy
        record.schemaVersion=3;record.algorithm=[];
    end
    expected = {'algorithm','format', 'schemaVersion', 'phase', 'method', 'time', 'acceptedStepSizes', ...
        'nSteps', 'nStages', 'history', 'massLhs', 'massRhs', 'coefficients', 'settings', ...
        'linearSolvers', 'factors'};
    exactFields(record, expected);
    if ~isequal(record.format, 'mdemat.odeWorkspace') || ~isequal(record.schemaVersion, 3) || ...
            ~isequal(record.phase, 'completed-step') || ~ischar(record.method) || ...
            ~isrow(record.method) || ~iscell(record.factors)
        invalid('Invalid completed-step workspace schema.');
    end
    validateClock(record.time);
    final = record.time.Final;
    % Split records are restored by their actual composition owner.
    if ~isempty(options.prototype)
        if ~isa(options.prototype,'mdemat.common.dae.structured.ConstrainedIntegrator')
            invalid('A trusted structured-method prototype is required.');
        end
        if legacy
            % Historical Be/RK tags describe the product-mass equation. A
            % fixed constructor validates identity; unknown variants cannot
            % acquire a historical built-in record through inheritance.
            known=construct(record.method,[record.time.Initial,final],record.nSteps,record.nStages);
            matches=strcmp(class(known),class(options.prototype));
        else
            matches=isstruct(record.algorithm)&&isscalar(record.algorithm)&& ...
                isequaln(record.algorithm,options.prototype.methodIdentity());
        end
        if ~matches,invalid('The trusted concrete prototype does not match this algorithm.');end
        integrator=options.prototype;before=captureProperties(integrator);
    else,integrator=[];end
            if ~isempty(record.factors), invalid('An unsplit method cannot contain factors.'); end
        validateWorkspaceSize(record.nSteps, record.nStages);
        if isempty(integrator)
            integrator=construct(record.method,[record.time.Initial,final],record.nSteps,record.nStages);
        end
        if integrator.NSteps ~= record.nSteps || integrator.NStages ~= record.nStages || ...
                ~iscell(record.history) || ~isequal(size(record.history), size(integrator.U0)) || ...
                ~numericTree(record.history) || ~numericTree(record.massLhs) || ~numericTree(record.massRhs)
            invalid('Method/history/mass axes do not match the workspace.');
        end
        names = {'alpha', 'beta', 'A', 'b', 'c', 'AI', 'AE', 'bI', 'bE'};
        names = names(cellfun(@(name) isprop(integrator, name), names));
        exactFields(record.coefficients, names);
        for index = 1:numel(names)
            name = names{index}; value = record.coefficients.(name);
            if ~isnumeric(value) || any(~isfinite(value), 'all')
                invalid('Method coefficients must be finite numeric arrays.');
            end
            prototype = integrator.(name);
            if ismember(name, {'A', 'AI', 'AE', 'b', 'c', 'bI', 'bE'}) && ...
                    ~isempty(prototype) && ~isequal(size(value), size(prototype))
                invalid('Butcher coefficient axes differ from this registered method.');
            end
        end
        try
            integrator.configureCoefficients(record.coefficients);
        catch failure
            invalid(['Saved method coefficients are invalid: ',failure.message]);
        end
        settingNames = {'NonlinearTolerance', 'NonlinearMaxIterations', 'Startup'};
        settingNames = settingNames(cellfun(@(name) isprop(integrator, name), settingNames));
        exactFields(record.settings, settingNames);
        for index = 1:numel(settingNames)
            name = settingNames{index}; value = record.settings.(name);
            if strcmp(name, 'Startup')
                if ~((isstring(value) && isscalar(value)) || (ischar(value) && isrow(value))) || ...
                        ~ismember(string(value), ["sdirk3", "legacy"])
                    invalid('Invalid BDF startup policy.');
                end
                integrator.Startup = value;
                continue;
            end
            if ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ~isfinite(value) || value <= 0
                invalid('Invalid nonlinear workspace setting.');
            end
            if strcmp(name, 'NonlinearMaxIterations') && value ~= fix(value)
                invalid('The nonlinear iteration limit must be an integer.');
            end
            integrator.(name) = value;
        end
        validateSolutionHistory(record.history, record.nSteps, record.time);
        validateBdfCoefficients(integrator);
        try
            validateTableau(integrator);
        catch failure
            invalid(['Saved tableau is invalid: ', failure.message]);
        end
        exactFields(record.linearSolvers, {'main', 'augment'});
        mainSolver=restoreSolver(record.linearSolvers.main,integrator.Solver);augmentSolver=[];
        if isprop(integrator, 'AugmentSolver')
            augmentSolver=restoreSolver(record.linearSolvers.augment,integrator.AugmentSolver);
        elseif ~isempty(record.linearSolvers.augment)
            invalid('This method does not have an augmented-system solver.');
        end
        integrator.bindStageSolvers(mainSolver,augmentSolver);
    validateAccepted(record.acceptedStepSizes, integrator.NSteps, record.time);
    if ~legacy&&(~strcmp(record.method,class(integrator))||~isequaln(record.algorithm,integrator.methodIdentity()))
        invalid('Concrete algorithm identity, version or parameters differ.');
    end
    integrator.installCompletedState(record.history,record.massLhs,record.massRhs,record.time,record.acceptedStepSizes);
catch exception
    % Restore the complete accepted numeric/configuration tuple before the
    % exception reaches the caller. No cleanup closes over a dying workspace.
    if ~isempty(before),restoreProperties(integrator,before);end
    if startsWith(exception.identifier, 'mdemat:ode:'), rethrow(exception); end
    failure = MException('mdemat:ode:InvalidCheckpoint', 'ODE workspace reconstruction failed.');
    throwAsCaller(addCause(failure, exception));
end
end

function integrator = construct(method, final, steps, stages)
method=char(erase(erase(erase(string(method),"mdemat.common.dae.structured."),"mdemat.common.dae."),"mdemat.common.ode."));
if strcmp(method, 'BdfIntegrator')
    invalid('The abstract BDF family has no concrete saved method.');
end
try
    integrator = mdemat.common.dae.structured.createIntegrator(method, final, nStages=stages);
catch exception
    if strcmp(exception.identifier, 'mdemat:ode:UnknownMethod')
        error('mdemat:ode:UnsupportedCheckpoint', 'Unregistered ODE method tag: %s.', method);
    end
    rethrow(exception);
end
if integrator.NSteps ~= steps, invalid('History count differs from the registered method.'); end
end

function validateWorkspaceSize(steps, stages)
% Bound constructor allocation before dispatching a saved generic tableau.
% These are checkpoint-workspace budgets, not claimed numerical order limits.
counts = {steps, stages};
for index = 1:2
    value = counts{index};
    if ~isa(value, 'double') || ~isscalar(value) || ~isreal(value) || ...
            ~isfinite(value) || value < 1 || value ~= fix(value) || value > 1024
        invalid('Method stage/history count is invalid or exceeds the checkpoint budget.');
    end
end
if steps > 100000/stages
    invalid('Method workspace exceeds the checkpoint allocation budget.');
end
end

function validateClock(time)
try
    mdemat.common.execution.validateTimeValue(time);
catch
    invalid('Invalid ordinary Time value.');
end
if time.Next ~= time.Now
    invalid('A checkpoint requires a completed-step boundary.');
end
if (time.Count == 1 && time.Now ~= time.Initial) || ...
        (time.Count > 1 && time.Now <= time.Initial)
    invalid('Accepted time and completed-step count disagree.');
end
end

function validateAccepted(history, steps, time)
if ~isa(history, 'double') || ~isreal(history) || ~isequal(size(history), [1, steps]) || ...
        any(~isfinite(history) | history < 0)
    invalid('Invalid accepted increment history.');
end
count = min(time.Count-1, steps);
if any(history(1:count) <= 0) || any(history(count+1:end) ~= 0)
    invalid('Accepted increments must be positive and zero-padded in newest-first order.');
end
total = sum(history);
elapsed = time.Now-time.Initial;
% Increments telescope between accepted endpoints. Translation of the time
% origin must not weaken this check (e.g. Initial=1e16, elapsed=2).
scale = max(abs([elapsed, total]));
tolerance = 8*max(1, count)*eps(scale);
if ~isfinite(total) || total > elapsed+tolerance || ...
        (time.Count-1 <= steps && abs(total-elapsed) > tolerance)
    invalid('Accepted increment history cannot represent this elapsed time.');
end
end

function record = convertV1(record)
% Convert only the original explicit v1 grammar; a legacy pending/sentinel
% Next field is not an accepted step and must not advance the restored time.
expected = {'format', 'schemaVersion', 'phase', 'method', 'timeline', ...
    'nSteps', 'nStages', 'history', 'massLhs', 'massRhs', 'coefficients', 'settings', ...
    'linearSolvers', 'factors'};
exactFields(record, expected);
old = record.timeline;
exactFields(old, {'Final', 'Now', 'Next', 'Count', 'NSteps', 'StepSizeQueue', 'OldStepSizeQueue'});
for name = ["Final", "Now", "Next", "Count", "NSteps"]
    value = old.(name);
    if ~isscalar(value)
        invalid('Invalid legacy timeline scalar.');
    end
    old.(name) = legacyClockDouble(value);
end
record.nSteps = legacyClockDouble(record.nSteps);
record.nStages = legacyClockDouble(record.nStages);
if old.Final < 0 || old.Now < 0 || old.Now > old.Final || old.Next < old.Now || ...
        old.Count < 1 || old.Count ~= fix(old.Count) || old.Count > flintmax || ...
        old.NSteps < 1 || old.NSteps ~= fix(old.NSteps) || old.NSteps > flintmax
    invalid('Invalid legacy timeline ordering or history size.');
end
expectedSteps = record.nSteps;
if ismember(record.method, {'LieTrotterIntegrator', 'StrangIntegrator'}), expectedSteps = 1; end
if ~isequal(old.NSteps, expectedSteps), invalid('Legacy history length differs from the method.'); end
for name = ["StepSizeQueue", "OldStepSizeQueue"]
    value = legacyClockDouble(old.(name));
    if ~isequal(size(value), [1, old.NSteps+1]) || any(value < 0)
        invalid('Invalid legacy step-size queue.');
    end
    old.(name) = value;
end
record = rmfield(record, 'timeline');
record.schemaVersion = 2;
record.time = struct('Initial', 0, 'Final', old.Final, 'Now', old.Now, ...
    'Next', old.Now, 'Count', old.Count);
record.acceptedStepSizes = old.StepSizeQueue(2:end);
end

function value = legacyClockDouble(value)
% Check original integer storage before MATLAB can round it to double.
if ~isnumeric(value) || ~isreal(value) || any(~isfinite(value), 'all')
    invalid('Legacy clock metadata must contain finite real numeric values.');
end
if isa(value, 'uint64')
    if any(value > uint64(flintmax), 'all')
        invalid('Legacy integer clock exceeds exact double integer capacity.');
    end
elseif isa(value, 'int64')
    bound = int64(flintmax);
    if any(value > bound | value < -bound, 'all')
        invalid('Legacy integer clock exceeds exact double integer capacity.');
    end
end
value = double(value);
end

function valid = numericTree(value)
if isnumeric(value)
    valid = allfinite(value);
elseif iscell(value)
    valid = all(cellfun(@numericTree, value), 'all');
else
    valid = false;
end
end

function exactFields(data, expected)
if ~isstruct(data) || ~isscalar(data) || ~isequal(sort(fieldnames(data)), sort(expected(:)))
    invalid('Checkpoint fields differ from the registered schema.');
end
end

function invalid(message)
error('mdemat:ode:InvalidCheckpoint', '%s', message);
end

function valid = plainTree(value)
allowed = {'double', 'single', 'logical', 'char', 'string', 'int8', 'uint8', ...
    'int16', 'uint16', 'int32', 'uint32', 'int64', 'uint64'};
if ismember(class(value), allowed)
    valid = true;
elseif iscell(value)
    valid = all(cellfun(@plainTree, value), 'all');
elseif isstruct(value)
    valid = all(cellfun(@plainTree, struct2cell(value)), 'all');
else
    valid = false;
end
end

function solver=restoreSolver(description,prototype)
if iscell(prototype)
    if ~iscell(description)||~isequal(size(description),size(prototype)),invalid('Linear solver stage axes differ.');end
    solver=cell(size(prototype));for k=1:numel(solver),solver{k}=restoreSolver(description{k},prototype{k});end
elseif isempty(prototype)&&isnumeric(prototype)
    if ~isempty(description),invalid('Unexpected linear policy.');end
    solver=[];
else
    trusted=[];
    if isstruct(prototype)&&isfield(prototype,'PendingPolicy'),trusted=prototype.PendingPolicy;
    elseif isa(prototype,'mdemat.common.linalg.LinearSolver'),trusted=prototype.settings();end
    concretePolicy=[];
    if isfield(description,'Format')&&strcmp(description.Format,'mdemat.stageLinearPolicy')
        exactFields(description,{'Format','Version','Policy','Concrete'});
        if ~isequal(description.Version,1),invalid('Unknown stage linear policy.');end
        policy=mdemat.common.linalg.restoreSolverPolicy(description.Policy,policyPrototype=trusted);
        concrete=description.Concrete;
        if ~isempty(concrete)
            if isa(prototype,'mdemat.common.linalg.LinearSolver')
                concretePolicy=mdemat.common.linalg.restoreSolverPolicy(concrete,prototype=prototype);
            else,concretePolicy=mdemat.common.linalg.restoreSolverPolicy(concrete,policyPrototype=policy);end
            if policy.method~="auto"&&~isequaln(policy,concretePolicy)
                invalid('The saved concrete linear algorithm and stage policy disagree.');
            end
        end
    else
        policy=mdemat.common.linalg.restoreSolverPolicy(description);concrete=[];
    end
    if policy.method=="auto"
        % Auto has no A: retain all controls until actual stage binding.
        solver=struct('PendingPolicy',policy,'Lhs',[],'Rhs',[],'LhsHash',[],'IsPrecomputed',false);
    elseif ~isempty(concrete)
        if isa(prototype,'mdemat.common.linalg.LinearSolver')
            solver=mdemat.common.linalg.restoreSolver(concrete,[],prototype=prototype);
        else
            % Only a fixed builtin identity can reach this branch. Runtime
            % inverse actions came from the trusted pending policy above.
            configured=mdemat.common.linalg.createLinearSolver([],concretePolicy);
            solver=mdemat.common.linalg.restoreSolver(concrete,[],prototype=configured);
        end
    else,solver=mdemat.common.linalg.createLinearSolver([],policy);end
end
end

function record=captureProperties(obj)
record=obj.captureWorkspace();
end
function restoreProperties(obj,record)
obj.restoreWorkspace(record);
end

function validateSolutionHistory(history, steps, time)
% After k completed steps, k newest pre-step values are used on continuation.
required = min(time.Count-1, steps);
shape = [];
for column = 1:steps
    for row = 1:size(history, 1)
        value = history{row, column};
        if column <= required && isempty(value)
            invalid('A used completed-step history slot is missing.');
        end
        if isempty(value), continue; end
        if isempty(shape), shape = size(value);
        elseif ~isequal(size(value), shape)
            invalid('Solution history slots must have consistent coefficient axes.');
        end
    end
end
end

function validateBdfCoefficients(integrator)
if ~isa(integrator, 'mdemat.common.dae.structured.BdfIntegrator'), return; end
if ~isrow(integrator.alpha) || isempty(integrator.alpha) || ...
        numel(integrator.alpha) > integrator.NSteps || ...
        ~isreal(integrator.alpha) || ~isscalar(integrator.beta) || ...
        ~isreal(integrator.beta) || integrator.beta <= 0
    invalid('BDF coefficient axes exceed method history or beta is invalid.');
end
end
