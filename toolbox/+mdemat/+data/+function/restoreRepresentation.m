function object=restoreRepresentation(description,restoreChild)
%RESTOREREPRESENTATION Decode an allowlisted numeric leaf record.
if nargin<2, restoreChild=@mdemat.data.function.restoreRepresentation; end
try
    if ~valueTree(description), invalid('Descriptors must contain plain values.'); end
    fields(description,{'schemaVersion','type','data'});
    version1=isequal(description.schemaVersion,1); version2=isequal(description.schemaVersion,2);
    if ~(version1||version2)||~ischar(description.type)||~isrow(description.type)
        invalid('Invalid numeric leaf schema.');
    end
    if version2&&~ismember(description.type,{'basis.cardinal'})
        invalid('Version two is defined only for logarithmic cardinal weights.');
    end
    data=description.data;
    switch description.type
        case 'basis.maxwell-hermite'
            fields(data,{'dimensions','order','temperature'});
            object=mdemat.data.function.MaxwellHermiteBasis(data.dimensions,data.order,data.temperature);
        case 'basis.recurrence'
            fields(data,{'kind','degree','normalized','lower','upper'});
            switch data.kind
                case 'LegendreBasis', object=mdemat.data.function.LegendreBasis(data.degree,isNormalized=data.normalized);
                case 'ChebyshevBasis', object=mdemat.data.function.ChebyshevBasis(data.degree,isNormalized=data.normalized);
                case 'HermiteBasis', object=mdemat.data.function.HermiteBasis(data.degree,isNormalized=data.normalized);
                case 'FourierBasis'
                    object=mdemat.data.function.FourierBasis(data.degree,isNormalized=data.normalized,lower=data.lower,upper=data.upper);
                case 'SphericalHarmonicBasis', object=mdemat.data.function.SphericalHarmonicBasis(data.degree,isNormalized=data.normalized);
                otherwise, error('mdemat:persistence:UnsupportedTag','Unknown spectral basis family.');
            end
        case 'basis.cardinal'
            expected = {'nodes','weights'};
            if version2, expected{end+1}='logWeights'; end
            fields(data,expected);
            object = mdemat.data.function.CardinalKernelBasis(data.nodes);
            saved = data.weights(:); canonical = object.Weights(:);
            if ~isequal(size(saved),size(canonical)) || ~isnumeric(saved) || ~isreal(saved) || ...
                    any(~isfinite(saved) | saved<0) || max(saved)<=0
                invalid('Saved cardinal weights do not match the node geometry.');
            end
            if version1
                if any(saved<=0) || any(abs(saved/max(saved)-canonical/max(canonical))>128*eps)
                    invalid('Saved cardinal weights do not match the node geometry.');
                end
            else
                logarithms=data.logWeights;
                if ~isnumeric(logarithms) || ~isreal(logarithms) || ~isvector(logarithms) || ...
                        ~isequal(size(logarithms(:)),size(object.LogWeights)) || any(~isfinite(logarithms)) || ...
                        any(abs(logarithms(:)-object.LogWeights)>128*eps(max(1,abs(object.LogWeights)))) || ...
                        any(abs(saved-canonical)>128*eps(max(realmin,abs(canonical))))
                    invalid('Saved logarithmic cardinal weights do not match the node geometry.');
                end
            end
        case 'basis.rbf'
            fields(data, {'nodes', 'kernel', 'epsilon'});
            object = mdemat.data.function.RbfKernelBasis(data.nodes, ...
                kernel=data.kernel, epsilon=data.epsilon);
        case {'basis.compiled','basis.compiled-orthogonal','basis.compiled-interpolation'}
            fields(data, {'dimensions', 'components', 'resource', 'definition'});
            switch description.type
                case 'basis.compiled',object=mdemat.data.function.CompiledFunction(data.dimensions,data.components,data.resource);
                case 'basis.compiled-orthogonal',object=mdemat.data.function.CompiledOrthogonalBasis(data.components,data.resource);
                otherwise
                    family=regexprep(data.resource,'_[0-9]+$','');
                    object=mdemat.data.function.CompiledInterpolationBasis(data.components,family);
            end
            if ~strcmp(object.Metadata.basisName,data.resource)
                error('mdemat:persistence:ResourceChanged','Saved compiled family and component count disagree.');
            end
            if object.NDims ~= data.dimensions, invalid('Compiled basis dimension changed.'); end
            definition = struct('schemaVersion', object.Metadata.schemaVersion, ...
                'derivativeOrders', object.Metadata.derivativeOrders, ...
                'functionText', {object.Metadata.functionText});
            if ~isequal(data.definition, definition)
                error('mdemat:persistence:ResourceChanged', ...
                    'Trusted numeric resource %s differs from the saved basis definition.', data.resource);
            end
        case 'function.separable'
            fields(data, {'factors', 'pattern'});
            object = mdemat.data.function.SeparableFunction( ...
                factors=restoreArray(data.factors,restoreChild), pattern=data.pattern);
        case 'function.constant'
            fields(data, {'dimensions', 'value'});
            object = mdemat.data.function.Constant(data.dimensions, data.value);
        case 'function.linear'
            fields(data, {'matrix', 'shift'}); object = mdemat.data.function.Linear(data.matrix, offset=data.shift);
        case 'function.maxwellian'
            fields(data, {'dimensions', 'temperature', 'center'});
            object = mdemat.data.function.Maxwellian(data.dimensions, ...
                temperature=data.temperature, center=data.center);
        case {'function.product', 'function.composition'}
            fields(data, {'lhs', 'rhs'});
            if strcmp(description.type, 'function.product')
                object = mdemat.data.function.Product(restoreFunctionChild(data.lhs,restoreChild), restoreFunctionChild(data.rhs,restoreChild));
            else
                object = mdemat.data.function.Composition(restoreFunctionChild(data.lhs,restoreChild), restoreFunctionChild(data.rhs,restoreChild));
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

function values=restoreArray(records,restoreChild)
if ~iscell(records), invalid('Record children must be a cell array.'); end
values=cell(1,numel(records));
for k=1:numel(records), values{k}=restoreFunctionChild(records{k},restoreChild); end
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

function object=restoreFunctionChild(description,restoreChild)
% Children of a function tree are functions, never spaces/algorithms.
if ~isstruct(description)||~isscalar(description)||~isfield(description,'type')|| ...
        ~ischar(description.type)||~isrow(description.type)|| ...
        ~(startsWith(description.type,'function.')||startsWith(description.type,'basis.'))
    invalid('A function representation cannot contain an algorithm or geometry child.');
end
object=restoreChild(description);
if ~isa(object,'mdemat.data.function.Function')
    invalid('Every restored function child must satisfy the Function contract.');
end
end
