function integrator=restoreIntegrator(record,options)
%RESTOREINTEGRATOR Restore a known composition or an explicitly trusted tree.
%   Built-in Lie/Strang and ordinary factors use fixed constructors. Unknown
%   variants need prototype=the actual matching tree, never saved-class feval.
%   v1/v2 product-workspace records retain their original equation meaning.
arguments
    record (1,1) struct
    options.prototype = []
end
if ~plainTree(record),invalid('Composition records must contain plain numeric/text values.');end
prototype=options.prototype;before=[];
if ~isempty(prototype)
    if ~isa(prototype,'mdemat.common.splitting.SeparableIntegrator')
        invalid('A trusted composition prototype is required.');
    end
    before=prototype.snapshot();
end
try
    integrator=restoreTree(record,prototype,0);
catch failure
    % Roll back synchronously, before the caller can observe the prototype.
    % No shared nested-workspace cleanup survives into function destruction.
    if ~isempty(before)
        try
            restoreTree(before,prototype,0);
        catch rollbackFailure
            failure=addCause(failure,rollbackFailure);
        end
    end
    if startsWith(failure.identifier,'mdemat:ode:'),rethrow(failure);end
    wrapped=MException('mdemat:ode:InvalidCheckpoint','Composition reconstruction failed.');
    throwAsCaller(addCause(wrapped,failure));
end
end

function result=restoreTree(record,prototype,depth)
if depth>64,invalid('Composition nesting exceeds the explicit restoration budget.');end
if ~isstruct(record)||~isscalar(record)||~isfield(record,'format'),invalid('Invalid factor record.');end
if strcmp(record.format,'mdemat.flowFactor')
    exactFields(record,{'format','schemaVersion','kind','configuration'});
    if ~isequal(record.schemaVersion,1)||~strcmp(record.kind,'ordinary'),invalid('Unknown flow-factor schema.');end
    config=record.configuration;
    if ~isempty(prototype)
        if ~ismethod(prototype,'configuration')||~isequaln(prototype.configuration(),config)
            invalid('The trusted flow factor does not match this configuration.');
        end
        result=prototype;
    else
        definition=config.Method;name=definition.Name;
        if ismember(string(name),["exrk","dirk","imexrk"])
            tableau=rmfield(definition,{'Name','Family','Steps'});
            result=mdemat.common.ode.createIntegrator(name,tableau=tableau);
        else
            result=mdemat.common.ode.createIntegrator(name);
        end
        if ~isequaln(result.configuration(),config)
            error('mdemat:ode:UnsupportedCheckpoint','This flow factor requires its exact trusted prototype.');
        end
    end
    return;
end
if strcmp(record.format,'mdemat.odeWorkspace')&&isempty(record.factors)
    if isempty(prototype),result=mdemat.common.dae.structured.restoreIntegrator(record);
    else,result=mdemat.common.dae.structured.restoreIntegrator(record,prototype=prototype);end
    return;
end
pure=strcmp(record.format,'mdemat.flowComposition');legacy=false;
if pure
    exactFields(record,{'format','schemaVersion','algorithm','factors'});
    if ~isequal(record.schemaVersion,1),invalid('Unknown flow-composition schema.');end
    tag=record.algorithm.Class;
else
    if isequal(record.schemaVersion,1),record=convertV1(record);end
    legacy=isequal(record.schemaVersion,2);
    if legacy,record.schemaVersion=3;record.algorithm=[];end
    exactFields(record,{'format','schemaVersion','phase','method','algorithm','time', ...
        'acceptedStepSizes','nSteps','nStages','history','massLhs','massRhs', ...
        'coefficients','settings','linearSolvers','factors'});
    if ~strcmp(record.format,'mdemat.odeWorkspace')||~isequal(record.schemaVersion,3)|| ...
            ~strcmp(record.phase,'completed-step')||record.nSteps~=0||record.nStages~=0|| ...
            ~isempty(record.history)||~isempty(record.massLhs)||~isempty(record.massRhs)|| ...
            ~isempty(fieldnames(record.coefficients))||~isempty(fieldnames(record.settings))|| ...
            ~isempty(fieldnames(record.linearSolvers))
        invalid('Invalid completed composition workspace.');
    end
    validateClock(record.time);validateAccepted(record.acceptedStepSizes,1,record.time);tag=record.method;
    if ~legacy&&(~isfield(record.algorithm,'Class')||~strcmp(tag,record.algorithm.Class))
        invalid('Saved method and exact algorithm identity disagree.');
    end
end
if ~iscell(record.factors)||~isrow(record.factors)||isempty(record.factors)||numel(record.factors)>4096
    invalid('Composition factors must be a bounded nonempty row cell.');
end
if ~isempty(prototype)
    if ~ismethod(prototype,'composeCandidate')||numel(record.factors)~=prototype.NFactors
        invalid('Prototype factor topology differs.');
    end
    if legacy
        if ~builtinTag(class(prototype))||~sameBuiltin(tag,class(prototype))
            invalid('A legacy record cannot certify an unknown variant.');
        end
    elseif ~isequaln(prototype.methodIdentity(),record.algorithm)
        invalid('The trusted composition identity differs.');
    end
end
factors=cell(size(record.factors));
for k=1:numel(factors)
    child=[];if ~isempty(prototype),child=prototype.Factors{k};end
    factors{k}=restoreTree(record.factors{k},child,depth+1);
end
if isempty(prototype)
    if sameBuiltin(tag,'mdemat.common.splitting.LieTrotterIntegrator')
        result=mdemat.common.splitting.LieTrotterIntegrator(factors=factors);
    elseif sameBuiltin(tag,'mdemat.common.splitting.StrangIntegrator')
        result=mdemat.common.splitting.StrangIntegrator(factors=factors);
    else
        error('mdemat:ode:UnsupportedCheckpoint','Unknown composition requires a trusted prototype.');
    end
else
    result=prototype;
end
if ~legacy&&~isequaln(result.methodIdentity(),record.algorithm)
    invalid('The reconstructed composition identity differs.');
end
if ~pure
    for k=1:numel(factors)
        if ~isequal(factors{k}.Time,record.time),invalid('Factor/macro accepted clocks differ.');end
    end
    result.restoreTime(record.time,record.acceptedStepSizes);
end
end
function yes=builtinTag(tag)
yes=sameBuiltin(tag,'mdemat.common.splitting.LieTrotterIntegrator')|| ...
    sameBuiltin(tag,'mdemat.common.splitting.StrangIntegrator');
end
function yes=sameBuiltin(tag,current)
[~,name]=fileparts(replace(string(current),'.','/'));
yes=any(string(tag)==[string(current),name,"mdemat.common.dae."+name]);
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

