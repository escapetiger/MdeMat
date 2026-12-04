function description=describeRepresentation(object,~)
%DESCRIBEREPRESENTATION Fixed numeric records owned by this package.
type=class(object); data=struct(); schemaVersion=1;
switch type
    case 'mdemat.data.geometry.Orthotope'
        tag = 'geometry.orthotope'; data.bounds = object.BBox;
    case {'mdemat.data.geometry.Sphere', 'mdemat.data.geometry.Ball'}
        if endsWith(type, '.Sphere'), tag = 'geometry.sphere'; else, tag = 'geometry.ball'; end
        data.center = object.Center; data.radius = object.Radius;
    case 'mdemat.data.geometry.Simplex'
        tag = 'geometry.simplex'; data.vertices = object.Vertices;
    case 'mdemat.data.geometry.Polytope'
        tag = 'geometry.polytope'; data.vertices = object.Vertices; data.faces = object.Faces;
    otherwise
        error('mdemat:persistence:UnsupportedRepresentation','Unsupported numeric leaf %s.',type);
end
description=struct('schemaVersion',schemaVersion,'type',tag,'data',data);
end
