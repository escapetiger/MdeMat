function mesh=restoreMesh(description)
%RESTOREMESH Rebuild numeric mesh data and verify declared periodic geometry.
%   The data codec preserves and checks supplied lattice/incidence values.
%   This computational boundary additionally checks complete geometric matching.
mesh=mdemat.data.mesh.restoreRepresentation(description);
if strcmp(description.type,'mesh.simplex')&&isequal(description.schemaVersion,2)
    definition=description.data.periodicity;
    if ~isempty(definition.Bounds)||~isempty(definition.Tolerance)
        matching=mdemat.common.geometry.matchPeriodicFaces(mesh,definition.Bounds,definition.Tolerance);
        if ~isequal(matching.FaceMap,description.data.facePeriodicity)|| ...
                ~isequal(matching.VertexMaps,reshape(description.data.vertexPeriodicity,1,[]))
            error('mdemat:persistence:InvalidDescriptor','Saved periodic maps disagree with their generating definition.');
        end
        mesh.setPeriodicity(matching);
    end
end
end
