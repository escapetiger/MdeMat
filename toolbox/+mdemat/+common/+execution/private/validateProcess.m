function process = validateProcess(process, required, allowed)
%VALIDATEPROCESS Validate a bounded function protocol without type dispatch.
if ~isstruct(process) || ~isscalar(process) || ...
    (~isempty(required)&&~all(isfield(process,required))) || ...
    ~all(ismember(fieldnames(process),allowed))
    error('mdemat:execution:InvalidProcess','Use the declared scalar process record.');
end
for k=1:numel(allowed)
    name=allowed{k};
    if ~isfield(process,name),continue;end
    if ismember(name,{'Mutable','SupportsRejection','WorkValueSafe','StateValueSafe'})
        if ~islogical(process.(name)) || ~isscalar(process.(name))
            error('mdemat:execution:InvalidProcess','%s must be a logical scalar.',name);
        end
    elseif ~isa(process.(name),'function_handle') || ~isscalar(process.(name))
        error('mdemat:execution:InvalidProcess','%s must be a scalar function handle.',name);
    end
end
end
