function description=describeSpace(object)
%DESCRIBESPACE Versioned FEM data plus actual mathematical method identity.
%   Numerical recipes and explicit expansions remain plain data. Cached
%   physical transforms/QRs are never serialized; saved class names do not
%   become executable constructors. Unknown derived behavior needs a trusted
%   matching instance supplied explicitly to restoreSpace.
if isa(object,'mdemat.common.fem.Space')&&isscalar(object)
    data=struct('mesh',mdemat.data.mesh.describeRepresentation(object.Mesh), ...
        'element',mdemat.common.fem.describeSpace(object.Element), ...
        'conformity',object.Conformity,'mapVersion',1,'dofMap',object.DofMap, ...
        'algorithm',struct('Class',class(object),'Version',1,'Parameters',struct()));
    description=struct('schemaVersion',5,'type','space.fem','data',data);
elseif isa(object,'mdemat.common.fem.Element')&&isscalar(object)
    if ~isempty(object.Recipe)
        data=struct('recipe',object.Recipe,'algorithm',object.algorithmIdentity());
        description=struct('schemaVersion',5,'type','element.recipe','data',data);
    else
        data=struct('geometry',mdemat.data.geometry.describeRepresentation(object.Geometry), ...
            'basis',mdemat.data.function.describeRepresentation(object.Basis), ...
            'representation',object.RepresentationType,'mass',object.Mass,'design',object.Design, ...
            'volume',describeRule(object.Volume),'flux',{{}},'algorithm',object.algorithmIdentity());
        flux=object.Flux;data.flux=arrayfun(@describeRule,flux,UniformOutput=false);data.flux=reshape(data.flux,1,[]);
        description=struct('schemaVersion',5,'type','element.expansion','data',data);
    end
else
    error('mdemat:persistence:UnsupportedRepresentation','No FEM descriptor for %s.',class(object));
end
end
function description=describeRule(rule)
if isempty(rule),description=struct('schemaVersion',1,'type','space.empty','data',struct());
else,description=mdemat.common.integrate.describeRepresentation(rule);end
end
