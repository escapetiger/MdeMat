function description=describeRepresentation(object,describeChild)
%DESCRIBEREPRESENTATION Fixed numeric records owned by this package.
if nargin<2, describeChild=@mdemat.data.function.describeRepresentation; end
type=class(object); data=struct(); schemaVersion=1;
switch type
    case 'mdemat.data.function.MaxwellHermiteBasis'
        tag='basis.maxwell-hermite'; data.dimensions=object.NDims;
        data.order=object.Order; data.temperature=object.Temperature;
    case {'mdemat.data.function.LegendreBasis','mdemat.data.function.HermiteBasis', ...
            'mdemat.data.function.ChebyshevBasis','mdemat.data.function.FourierBasis', ...
            'mdemat.data.function.SphericalHarmonicBasis'}
        tag='basis.recurrence'; data.kind=erase(class(object),'mdemat.data.function.');
        data.degree=object.MaxDegree; data.normalized=object.IsNormalized;
        data.lower=[]; data.upper=[];
        if isa(object,'mdemat.data.function.FourierBasis'), data.lower=object.Lower; data.upper=object.Upper; end
    case 'mdemat.data.function.CardinalKernelBasis'
        schemaVersion = 2;
        tag = 'basis.cardinal'; data.nodes = object.Nodes; data.weights = object.Weights;
        data.logWeights = object.LogWeights;
    case 'mdemat.data.function.RbfKernelBasis'
        tag = 'basis.rbf'; data.nodes = object.Nodes;
        data.kernel = object.Kernel; data.epsilon = object.Epsilon;
    case {'mdemat.data.function.CompiledFunction','mdemat.data.function.CompiledOrthogonalBasis','mdemat.data.function.CompiledInterpolationBasis'}
        tag='basis.compiled';
        if isa(object,'mdemat.data.function.CompiledOrthogonalBasis'),tag='basis.compiled-orthogonal';end
        if isa(object,'mdemat.data.function.CompiledInterpolationBasis'),tag='basis.compiled-interpolation';end
        data.dimensions=object.NDims; data.components=object.NCodims;
        data.resource=object.Metadata.basisName;
        data.definition=struct('schemaVersion',object.Metadata.schemaVersion, ...
            'derivativeOrders',object.Metadata.derivativeOrders,'functionText',{object.Metadata.functionText});
    case 'mdemat.data.function.SeparableFunction'
        tag = 'function.separable'; data.factors = describeArray(object.Factors,describeChild);
        data.pattern = char(object.PatternKind);
    case 'mdemat.data.function.Constant'
        tag = 'function.constant'; data.dimensions = object.NDims; data.value = object.Value;
    case 'mdemat.data.function.Linear'
        tag = 'function.linear'; data.matrix = object.A; data.shift = object.Offset;
    case 'mdemat.data.function.Maxwellian'
        tag = 'function.maxwellian'; data.dimensions = object.NDims;
        data.temperature = object.Temperature; data.center = object.Center;
    case {'mdemat.data.function.Product', 'mdemat.data.function.Composition'}
        if endsWith(type, '.Product'), tag = 'function.product'; else, tag = 'function.composition'; end
        data.lhs = describeChild(object.Lhs);
        data.rhs = describeChild(object.Rhs);
    otherwise
        error('mdemat:persistence:UnsupportedRepresentation','Unsupported numeric leaf %s.',type);
end
description=struct('schemaVersion',schemaVersion,'type',tag,'data',data);
end

function records=describeArray(objects,describeChild)
records=cell(1,numel(objects));
for k=1:numel(objects)
    if iscell(objects), value=objects{k}; else, value=objects(k); end
    records{k}=describeChild(value);
end
end
