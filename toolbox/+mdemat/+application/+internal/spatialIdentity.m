function identity=spatialIdentity(spaces,parameters)
%SPATIALIDENTITY Bind local spatial caches without copying mesh/space records.
% Space identity and element mathematics are stable owner declarations. Extra
% algorithm knobs are explicit ordinary values; callbacks remain frozen for
% the prepared lifetime and require reset before external reconfiguration.
if ~iscell(spaces),spaces={spaces};end
if ~isstruct(parameters)||~isscalar(parameters)||~mdemat.utils.base.isPlainValue(parameters)
    error('mdemat:application:SpatialParameters','Declare spatial parameters as a scalar ordinary-value struct.');
end
bindings=cell(size(spaces));
for k=1:numel(spaces)
    space=spaces{k};
    bindings{k}=struct('Space',space.Identity,'Element',space.Element.algorithmIdentity());
end
identity=struct('Spaces',{bindings},'Parameters',parameters);
end
