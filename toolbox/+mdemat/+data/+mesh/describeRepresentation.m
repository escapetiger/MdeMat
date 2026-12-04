function description=describeRepresentation(object,~)
%DESCRIBEREPRESENTATION Fixed numeric records owned by this package.
type=class(object); data=struct(); schemaVersion=1;
switch type
    case 'mdemat.data.mesh.Grid'
        if object.IsUniform
            tag = 'mesh.uniform'; data.bounds = object.BBox.';
            data.resolution = object.Resolution;
        else
            tag = 'mesh.grid'; data.vertices = object.Vertices;
        end
        data.boundary = object.Boundary;
    case 'mdemat.data.mesh.Triangulation'
        schemaVersion = 2;
        tag = 'mesh.simplex';
        data.vertices = object.Vertices; data.elements = object.Elements;
        data.boundary = object.Boundary;
        data.vertexPeriodicity = object.VertexToVertexTables;
        data.facePeriodicity = object.FaceToFaceTable;
        data.periodicity = object.Periodicity;
    case 'mdemat.data.mesh.Graph'
        tag = 'graph'; data.vertices = object.Vertices; data.edges = object.Edges;
    case 'mdemat.data.mesh.SeparableGraph'
        tag = 'graph.separable'; data.vertices = object.Vertices; data.edges = object.Edges;
    otherwise
        error('mdemat:persistence:UnsupportedRepresentation','Unsupported numeric leaf %s.',type);
end
description=struct('schemaVersion',schemaVersion,'type',tag,'data',data);
end
