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
        case 'geometry.orthotope'
            fields(data, {'bounds'}); object = mdemat.data.geometry.Orthotope(data.bounds);
        case {'geometry.sphere', 'geometry.ball'}
            fields(data, {'center', 'radius'});
            if strcmp(description.type, 'geometry.sphere')
                object = mdemat.data.geometry.Sphere(data.center, data.radius);
            else
                object = mdemat.data.geometry.Ball(data.center, data.radius);
            end
        case 'geometry.simplex'
            fields(data, {'vertices'}); object = mdemat.data.geometry.Simplex(data.vertices);
        case 'geometry.polytope'
            fields(data, {'vertices', 'faces'});
            object = mdemat.data.geometry.Polytope(data.vertices, data.faces);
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
