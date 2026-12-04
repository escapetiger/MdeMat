function object=restoreRepresentation(description,~)
%RESTOREREPRESENTATION Decode an allowlisted numeric leaf record.
try
    if ~valueTree(description), invalid('Descriptors must contain plain values.'); end
    fields(description,{'schemaVersion','type','data'});
    version1=isequal(description.schemaVersion,1); version2=isequal(description.schemaVersion,2);
    if ~(version1||version2)||~ischar(description.type)||~isrow(description.type)
        invalid('Invalid numeric leaf schema.');
    end
    if version2&&~ismember(description.type,{'mesh.simplex','basis.cardinal'})
        invalid('Version two is defined only for simplex meshes and cardinal weights.');
    end
    data=description.data;
    switch description.type
        case 'mesh.uniform'
            fields(data, {'bounds', 'resolution', 'boundary'});
            object = mdemat.data.mesh.Grid.uniform(data.bounds, data.resolution);
            if ~isequal(object.Boundary, data.boundary), invalid('Saved boundary does not match the mesh geometry.'); end
        case 'mesh.grid'
            fields(data, {'vertices', 'boundary'});
            object = mdemat.data.mesh.Grid(data.vertices); if ~isequal(object.Boundary, data.boundary), invalid('Saved boundary does not match the mesh geometry.'); end
        case 'mesh.simplex'
            expected = {'vertices', 'elements', 'boundary', 'vertexPeriodicity', 'facePeriodicity'};
            if version2, expected{end+1} = 'periodicity'; end
            fields(data, expected);
            object = mdemat.data.mesh.Triangulation(data.vertices, data.elements);
            vertexTables = data.vertexPeriodicity; faceTable = data.facePeriodicity;
            if isempty(vertexTables), vertexTables = {}; end
            if isempty(faceTable), faceTable = sparse(object.NFaces, object.NFaces); end
            if version1
                object.restorePeriodicity(vertexTables, faceTable, data.boundary);
            else
                fields(data.periodicity, {'Bounds', 'Tolerance'});
                definition = data.periodicity;
                if isempty(definition.Bounds) && isempty(definition.Tolerance)
                    object.restorePeriodicity(vertexTables, faceTable, data.boundary);
                else
                    if ~isequal(data.boundary(:), object.Boundary(:))
                        invalid('Saved boundary does not match the simplex mesh geometry.');
                    end
                    % Preserve the complete mathematical definition even
                    % when a Space owner uses this numeric leaf decoder.
                    % setPeriodicity validates only the supplied lattice and
                    % incidences; searching for matches remains in common.
                    matching = struct('Version', 1, 'Bounds', definition.Bounds, ...
                        'Tolerance', definition.Tolerance, ...
                        'VertexMaps', {vertexTables}, 'FaceMap', faceTable);
                    object.setPeriodicity(matching);
                end
            end
        case {'graph', 'graph.separable'}
            fields(data, {'vertices', 'edges'});
            if strcmp(description.type, 'graph')
                object = mdemat.data.mesh.Graph(data.vertices, data.edges);
            else
                object = mdemat.data.mesh.SeparableGraph(data.vertices, data.edges);
            end
        otherwise
            error('mdemat:persistence:UnsupportedTag','Unknown numeric leaf tag: %s.',description.type);
    end
catch exception
    if startsWith(exception.identifier,'mdemat:persistence:'), rethrow(exception); end
    failure=MException('mdemat:persistence:InvalidDescriptor','Numeric leaf reconstruction failed.');
    throwAsCaller(addCause(failure,exception));
end
end

function fields(data, expected)
if ~isstruct(data) || ~isscalar(data) || ~isequal(sort(fieldnames(data)), sort(expected(:)))
    invalid('Descriptor fields do not match the registered schema.');
end
end

function invalid(message)
error('mdemat:persistence:InvalidDescriptor', '%s', message);
end

function valid = valueTree(value)
allowed = {'double', 'single', 'logical', 'char', 'string', 'int8', 'uint8', ...
    'int16', 'uint16', 'int32', 'uint32', 'int64', 'uint64'};
if ismember(class(value), allowed)
    valid = true;
elseif iscell(value)
    valid = all(cellfun(@valueTree, value), 'all');
elseif isstruct(value)
    valid = all(cellfun(@valueTree, struct2cell(value)), 'all');
else
    valid = false;
end
end
