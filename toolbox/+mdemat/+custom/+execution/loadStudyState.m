function [state, provenance] = loadStudyState(filename, prototype, options)
%LOADSTUDYSTATE Bind an explicit model and validate scientific reuse policy.
%   Default spaces/physical parameters must match PROTOTYPE. spacePolicy="any"
%   explicitly permits a reference on a different space. identity=expected
%   verifies a saveStudyState envelope; raw old State/checkpoint records remain
%   loadable but cannot silently claim an unavailable scientific identity.
arguments
    filename {mustBeTextScalar}
    prototype mdemat.custom.execution.State
    options.identity (1,1) struct = struct()
    options.expectedTime double {mustBeReal,mustBeScalarOrEmpty,mustBeFinite} = []
    options.spacePolicy (1,1) string {mustBeMember(options.spacePolicy,["prototype","any"])} = "prototype"
    options.legacyPolicy (1,1) string {mustBeMember(options.legacyPolicy,["require-identity","parameters-only"])} = "require-identity"
end
record = mdemat.utils.io.readRecord(filename);
format = 'mdemat.state'; savedIdentity = struct();
if isstruct(record) && isscalar(record) && isfield(record,'format')
    format = record.format;
    if isequal(format,'mdemat.studyState')
        fields = {'format';'schemaVersion';'identity';'state'};
        if ~isequal(sort(fieldnames(record)),sort(fields)) || ~isequal(record.schemaVersion,1) || ...
                ~isstruct(record.identity) || ~isscalar(record.identity) || isempty(fieldnames(record.identity))
            error('mdemat:study:InvalidStateEnvelope','Invalid scientific study-state envelope.');
        end
        savedIdentity = record.identity; record = record.state;
    elseif isequal(format,'mdemat.molCheckpoint')
        checkpoint = mdemat.custom.execution.readCheckpoint(filename);
        record = checkpoint.state;
    end
end
prototypeRecord = prototype.snapshot(omitCallbacks=true);
record = mdemat.custom.execution.State.validateRecord(record,prototypeRecord.kind);
if ~isequaln(ordered(record.parameters),ordered(prototypeRecord.parameters))
    error('mdemat:study:PhysicalIdentity','Saved physical parameters differ from the explicitly requested model.');
end
if options.spacePolicy == "prototype" && ~isequaln(ordered(record.spaces),ordered(prototypeRecord.spaces))
    error('mdemat:study:SpaceIdentity','Saved spaces differ; select spacePolicy="any" only for an intentional cross-space reference.');
end
identityStatus = 'UNVERIFIED';
if ~isempty(fieldnames(options.identity))
    if isempty(fieldnames(savedIdentity))
        if options.legacyPolicy ~= "parameters-only"
            error('mdemat:study:MissingIdentity','This legacy record has no owner identity; import explicitly or compute a verified new study.');
        end
        identityStatus = 'LEGACY_PARAMETERS_ONLY';
    elseif ~isequaln(ordered(savedIdentity),ordered(options.identity))
        error('mdemat:study:ScientificIdentity','Saved scientific identity differs from the requested study.');
    else
        identityStatus = 'VERIFIED';
    end
end
acceptedTime = [];
if isfield(record.history,'time') && ~isempty(record.history.time), acceptedTime = record.history.time(end); end
if ~isempty(options.expectedTime)
    if isempty(acceptedTime) || ~isreal(acceptedTime) || ~isfinite(acceptedTime) || ...
            abs(acceptedTime-options.expectedTime) > 32*eps(max(abs([acceptedTime,options.expectedTime])))
        error('mdemat:study:TimeIdentity','The record does not contain the requested accepted physical time.');
    end
end
callbacks = struct();
for index = 1:numel(record.callbackNames)
    name = record.callbackNames{index};
    if ~isfield(prototype.Coefs,name) || ~isa(prototype.Coefs.(name),'function_handle')
        error('mdemat:study:MissingCallback','The explicit research model does not supply callback %s.',name);
    end
    callbacks.(name) = prototype.Coefs.(name);
end
state=prototype.copy();
state.restoreSnapshot(record,callbacks=callbacks,restoreSpaces=options.spacePolicy=="any");
provenance = struct('File',char(filename),'Format',format,'IdentityStatus',identityStatus, ...
    'Identity',savedIdentity,'SpacePolicy',char(options.spacePolicy), ...
    'AcceptedTime',acceptedTime,'ExpectedTime',options.expectedTime, ...
    'CallbackIdentity','Explicit caller bindings; executable callback code is not serialized or certified.');
end

function value = ordered(value)
if isstruct(value)
    value = orderfields(value);
    names = fieldnames(value);
    for item = 1:numel(value)
        for index = 1:numel(names), value(item).(names{index}) = ordered(value(item).(names{index})); end
    end
elseif iscell(value)
    for index = 1:numel(value), value{index} = ordered(value{index}); end
end
end
