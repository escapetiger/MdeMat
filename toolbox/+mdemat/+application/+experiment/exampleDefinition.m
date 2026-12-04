function definition=exampleDefinition(id)
%EXAMPLEDEFINITION Resolve one trusted, declared example identifier.
%   The identifier is the public function name, not an arbitrary file path.
arguments
    id (1,1) string
end
catalog=mdemat.application.experiment.exampleCatalog(id=id);
match=find([catalog.Id]==id);
if numel(match)~=1
    error('mdemat:experiment:UnknownExample','Unknown example identifier: %s.',id);
end
definition=catalog(match);
end
