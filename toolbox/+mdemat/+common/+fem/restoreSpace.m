function object=restoreSpace(description,options)
%RESTORESPACE Decode versioned FEM data and fixed element record tags.
% Sobolev-class record tags produce the concrete Element class.
% Saved constructors, callbacks and arbitrary executable expressions fail.
arguments
    description (1,1) struct
    options.prototype = []
end
try
    if ~valueTree(description), invalid('Descriptions must contain plain values.'); end
    fields(description,{'schemaVersion','type','data'});
    if isequal(description.schemaVersion,5)
        object=restoreCurrent(description,options.prototype);return
    end
    if ~ischar(description.type)||~isrow(description.type)|| ...
            ~isscalar(description.schemaVersion)||~ismember(description.schemaVersion,[1,2,3,4])|| ...
            ~isstruct(description.data)||~isscalar(description.data)
        invalid('Invalid FEM descriptor envelope.');
    end
    data=description.data; tag=description.type; version=description.schemaVersion;
    if version>=3 && ~ismember(tag,{'space.fem','element.recipe','element.expansion'})
        error('mdemat:persistence:UnsupportedTag','Unknown native FEM record tag: %s.',tag);
    end
    switch tag
        case 'element.sl-orthotope'
            error('mdemat:persistence:UnsupportedTag','Characteristic workspaces are restored by their custom owner.');
        case 'space.fem'
            if version==1
                fields(data,{'mesh','element'});
                object=mdemat.common.fem.Space(mdemat.common.geometry.restoreMesh(data.mesh),mdemat.common.fem.restoreSpace(data.element));
            elseif version==3
                fields(data,{'mesh','element','conformity','mapVersion','dofMap'});
                if ~isequal(data.mapVersion,1), invalid('Unsupported canonical numbering version.'); end
                object=mdemat.common.fem.Space(mdemat.common.geometry.restoreMesh(data.mesh),mdemat.common.fem.restoreSpace(data.element),conformity=data.conformity);
                if ~isequal(object.DofMap,data.dofMap), invalid('Saved canonical numbering disagrees with the reconstructed space.'); end
            else
                invalid('Unsupported FEM space schema version.');
            end
        case 'space.mesh'
            if version~=1, invalid('Unsupported mesh-space schema version.'); end
            fields(data,{'mesh'});object=mdemat.common.geometry.restoreMesh(data.mesh);
        case 'element.recipe'
            if version~=3, invalid('Unsupported recipe schema version.'); end
            fields(data,{'recipe'});validateRecipe(data.recipe);
            object=mdemat.common.fem.Element(data.recipe);
        case 'element.expansion'
            if version==4
                fields(data,{'geometry','basis','representation','mass','design','volume','flux'});
                basis=mdemat.data.function.restoreRepresentation(data.basis);
                object=mdemat.common.fem.Element(mdemat.data.geometry.restoreRepresentation(data.geometry),basis, ...
                    restoreRule(data.volume),restoreFlux(data.flux),representation=data.representation,mass=data.mass,design=data.design);
            elseif version==3
                fields(data,{'geometry','approximator','volume','flux'});
                object=legacyExpansion(data);
            else
                invalid('Unsupported expansion schema version.');
            end
        case {'element.base','element.l2','element.h1','element.broken', ...
                'element.l2-orthotope','element.broken-orthotope'}
            if version~=1, invalid('Unsupported historical element version.'); end
            expected={'geometry','approximator'};volume=[];flux=[];
            if ~strcmp(tag,'element.base'),expected{end+1}='volume';end
            if ismember(tag,{'element.broken','element.broken-orthotope'}),expected{end+1}='flux';end
            fields(data,expected);
            if isfield(data,'volume'),volume=restoreRule(data.volume);end
            if isfield(data,'flux'),flux=restoreFlux(data.flux);end
            a=mdemat.internal.restoreCoefficientDefinition(data.approximator);
            object=mdemat.common.fem.Element(mdemat.data.geometry.restoreRepresentation(data.geometry),a.Basis,volume,flux, ...
                representation=a.RepresentationType,mass=a.Mass,design=a.Design);
        otherwise
            error('mdemat:persistence:UnsupportedTag','This tag is not a FEM element or space.');
    end
catch exception
    if startsWith(exception.identifier,'mdemat:persistence:'), rethrow(exception); end
    failure=MException('mdemat:persistence:InvalidDescriptor','FEM reconstruction failed.');
    throwAsCaller(addCause(failure,exception));
end
end
function object=legacyExpansion(data)
a=mdemat.internal.restoreCoefficientDefinition(data.approximator);
object=mdemat.common.fem.Element(mdemat.data.geometry.restoreRepresentation(data.geometry),a.Basis, ...
    restoreRule(data.volume),restoreFlux(data.flux),representation=a.RepresentationType,mass=a.Mass,design=a.Design);
end
function object=restoreRule(description)
if isequal(description,struct('schemaVersion',1,'type','space.empty','data',struct())),object=[];
else,object=mdemat.common.integrate.restoreRepresentation(description);end
end
function flux=restoreFlux(records)
if ~iscell(records),invalid('Face quadratures must be a cell array.');end
parts=cellfun(@restoreRule,records,UniformOutput=false);
if isempty(parts),flux=[];else,flux=[parts{:}];end
end
function validateRecipe(r)
fields(r,{'Family','CellType','Degree','DegreeConvention','Conformity','ValueShape', ...
    'EmbeddedSubdegree','EmbeddedSuperdegree','MappingKind','DualVariant', ...
    'ReferenceVertices','Entities','Exponents','Coefficients','Dofs','NDofs','Constraints'});
families=["Lagrange","Modal","CrouzeixRaviart","Hermite","BognerFoxSchmit", ...
    "Morley","Bell","Argyris","RaviartThomas","BrezziDouglasMarini","NedelecFirst","NedelecSecond"];
if ~isscalar(string(r.Family))||~ismember(string(r.Family),families)|| ...
        ~isscalar(r.ValueShape)||~ismember(r.ValueShape,[1,2,3,4])|| ...
        ~isnumeric(r.ReferenceVertices)||~isreal(r.ReferenceVertices)||any(~isfinite(r.ReferenceVertices(:)))|| ...
        ~isnumeric(r.Exponents)||size(r.Exponents,2)~=size(r.ReferenceVertices,1)|| ...
        any(~isfinite(r.Exponents(:))|r.Exponents(:)<0|r.Exponents(:)~=fix(r.Exponents(:)))|| ...
        ~isnumeric(r.Coefficients)||size(r.Coefficients,1)~=size(r.Exponents,1)|| ...
        size(r.Coefficients,2)~=r.ValueShape||any(~isfinite(r.Coefficients(:)))|| ...
        ~isscalar(r.NDofs)||r.NDofs<1||r.NDofs~=fix(r.NDofs)||numel(r.Dofs)~=r.NDofs
    invalid('Malformed numeric finite-element recipe.');
end
prototype=mdemat.common.fem.elementDof(0,1,1,"value",size(r.ReferenceVertices,1));
if ~isstruct(r.Dofs)||~isequal(sort(fieldnames(r.Dofs)),sort(fieldnames(prototype)))
    invalid('Malformed finite-element dual descriptors.');
end
topology=mdemat.data.mesh.referenceCell(r.CellType);d=topology.NDims;
if ~isequal(r.ReferenceVertices,topology.Vertices)||~isequal(r.Entities,topology.Entities)|| ...
        ~isnumeric(r.Degree)||~isscalar(r.Degree)||~isreal(r.Degree)||~isfinite(r.Degree)||r.Degree<0||r.Degree~=fix(r.Degree)|| ...
        ~ismember(string(r.MappingKind),["identity","physicalDual","contravariantPiola","covariantPiola"])
    invalid('Malformed reference topology or mapping metadata.');
end
switch string(r.Family)
    case "Lagrange",expected=["H1","L2"];mapping="identity";
    case "Modal",expected="L2";mapping="identity";
    case "CrouzeixRaviart",expected="nonconformingH1";mapping="identity";
    case "Hermite"
        if d==1,expected="H2";else,expected="H1";end
        mapping="physicalDual";
    case "Morley",expected="nonconformingH2";mapping="physicalDual";
    case {"Bell","Argyris","BognerFoxSchmit"},expected="H2";mapping="physicalDual";
    case {"RaviartThomas","BrezziDouglasMarini"},expected="Hdiv";mapping="contravariantPiola";
    otherwise,expected="Hcurl";mapping="covariantPiola";
end
if ~isscalar(string(r.Conformity))||~ismember(string(r.Conformity),expected)||string(r.MappingKind)~=mapping|| ...
        (string(r.Family)=="Lagrange"&&r.Degree==0&&string(r.Conformity)~="L2")
    invalid('The recipe family does not provide its declared conformity.');
end
kinds=["value","derivative","valueMean","scalarMoment","normalDerivativeMean", ...
    "normalDerivativePoint","normalMoment","tangentMoment","vectorMoment"];
for a=1:r.NDofs
    q=r.Dofs(a);k=q.EntityDimension;
    if ~isscalar(k)||~isreal(k)||~isfinite(k)||k~=fix(k)||k<0||k>d|| ...
            ~isscalar(q.EntityIndex)||~isreal(q.EntityIndex)||~isfinite(q.EntityIndex)|| ...
            q.EntityIndex~=fix(q.EntityIndex)||q.EntityIndex<1||q.EntityIndex>numel(r.Entities{k+1})|| ...
            ~isscalar(q.Slot)||~isreal(q.Slot)||~isfinite(q.Slot)||q.Slot<1||q.Slot~=fix(q.Slot)|| ...
            ~isscalar(string(q.Kind))||~ismember(string(q.Kind),kinds)|| ...
            ~isnumeric(q.DerivativeOrders)||~isequal(size(q.DerivativeOrders),[1,d])|| ...
            any(~isfinite(q.DerivativeOrders)|q.DerivativeOrders<0|q.DerivativeOrders~=fix(q.DerivativeOrders))|| ...
            sum(q.DerivativeOrders)>2
        invalid('Malformed finite-element entity dual.');
    end
end
% Independently reject a saved candidate set which no longer defines a
% unisolvent local element. This does not replace its saved coefficients.
mdemat.common.fem.elementBasisTransform(r,mdemat.common.fem.referenceCellGeometry(r.CellType));
end
function fields(data,expected)
if ~isstruct(data)||~isscalar(data)||~isequal(sort(fieldnames(data)),sort(expected(:)))
    invalid('Descriptor fields do not match the registered schema.');
end
end
function invalid(message)
error('mdemat:persistence:InvalidDescriptor','%s',message);
end
function valid=valueTree(value)
allowed={'double','single','logical','char','string','int8','uint8','int16','uint16','int32','uint32','int64','uint64'};
if ismember(class(value),allowed)
    valid=true;
elseif iscell(value)
    valid=all(cellfun(@valueTree,value),'all');
elseif isstruct(value)
    valid=all(cellfun(@valueTree,struct2cell(value)),'all');
else
    valid=false;
end
end

function object=restoreCurrent(description,prototype)
data=description.data;tag=description.type;
if ~ischar(tag)||~isrow(tag)||~isstruct(data)||~isscalar(data)||~isfield(data,'algorithm')
    invalid('Invalid current FEM identity envelope.');
end
identity=data.algorithm;fields(identity,{'Class','Version','Parameters'});
if ~ischar(identity.Class)||~isrow(identity.Class)||~isscalar(identity.Version)|| ...
        ~isnumeric(identity.Version)||~isfinite(identity.Version)||identity.Version<1||identity.Version~=fix(identity.Version)|| ...
        ~isstruct(identity.Parameters)||~isscalar(identity.Parameters)
    invalid('Invalid mathematical method identity.');
end
if ~isempty(prototype)
    % A trusted mathematical object is never reconstructed as its parent.
    % This explicitly returns the caller's instance, after exact validation;
    % request independence by supplying a separately constructed prototype.
    if ~isscalar(prototype)||~strcmp(class(prototype),identity.Class)|| ...
            ~isequaln(mdemat.common.fem.describeSpace(prototype),description)
        error('mdemat:persistence:PrototypeMismatch','The trusted FEM instance does not match the record.');
    end
    object=prototype;return
end
if strcmp(tag,'space.fem')
    fields(data,{'mesh','element','conformity','mapVersion','dofMap','algorithm'});
    if ~strcmp(identity.Class,'mdemat.common.fem.Space')
        error('mdemat:persistence:UnsupportedRepresentation','A derived FEM space requires its actual trusted instance.');
    end
    if ~isequal(data.mapVersion,1),invalid('Unknown canonical numbering version.');end
    object=mdemat.common.fem.Space(mdemat.data.mesh.restoreRepresentation(data.mesh), ...
        mdemat.common.fem.restoreSpace(data.element),conformity=data.conformity);
    if ~isequal(object.DofMap,data.dofMap)||~isequal(identity,struct('Class',class(object),'Version',1,'Parameters',struct()))
        invalid('Saved canonical numbering or space identity disagrees.');
    end
elseif strcmp(tag,'element.recipe')
    fields(data,{'recipe','algorithm'});validateRecipe(data.recipe);
    object=recipeClass(identity.Class,data.recipe);
    if ~isequaln(object.algorithmIdentity(),identity),invalid('A built-in element identity disagrees with its record.');end
elseif strcmp(tag,'element.expansion')
    fields(data,{'geometry','basis','representation','mass','design','volume','flux','algorithm'});
    args={mdemat.data.geometry.restoreRepresentation(data.geometry),mdemat.data.function.restoreRepresentation(data.basis), ...
        restoreRule(data.volume),restoreFlux(data.flux),'representation',data.representation,'mass',data.mass,'design',data.design};
    switch identity.Class
        case 'mdemat.common.fem.Element',object=mdemat.common.fem.Element(args{:});
        case 'mdemat.common.fem.element.ExpansionElement',object=mdemat.common.fem.element.ExpansionElement(args{:});
        case 'mdemat.common.fem.element.ModalExpansionElement',object=mdemat.common.fem.element.ModalExpansionElement(args{:});
        case 'mdemat.common.fem.element.NodalExpansionElement',object=mdemat.common.fem.element.NodalExpansionElement(args{:});
        otherwise,error('mdemat:persistence:UnsupportedRepresentation','A derived expansion requires its actual trusted instance.');
    end
    if ~isequaln(object.algorithmIdentity(),identity),invalid('A built-in expansion identity disagrees.');end
else
    error('mdemat:persistence:UnsupportedTag','Unknown current FEM record tag.');
end
end
function object=recipeClass(name,r)
% An explicit built-in allowlist; never feval/str2func a saved name.
switch name
    case 'mdemat.common.fem.Element',object=mdemat.common.fem.Element(r);
    case 'mdemat.common.fem.element.LagrangeElement',object=mdemat.common.fem.element.LagrangeElement(r);
    case 'mdemat.common.fem.element.ModalElement',object=mdemat.common.fem.element.ModalElement(r);
    case 'mdemat.common.fem.element.CrouzeixRaviartElement',object=mdemat.common.fem.element.CrouzeixRaviartElement(r);
    case 'mdemat.common.fem.element.HermiteElement',object=mdemat.common.fem.element.HermiteElement(r);
    case 'mdemat.common.fem.element.BognerFoxSchmitElement',object=mdemat.common.fem.element.BognerFoxSchmitElement(r);
    case 'mdemat.common.fem.element.MorleyElement',object=mdemat.common.fem.element.MorleyElement(r);
    case 'mdemat.common.fem.element.BellElement',object=mdemat.common.fem.element.BellElement(r);
    case 'mdemat.common.fem.element.ArgyrisElement',object=mdemat.common.fem.element.ArgyrisElement(r);
    case 'mdemat.common.fem.element.RaviartThomasElement',object=mdemat.common.fem.element.RaviartThomasElement(r);
    case 'mdemat.common.fem.element.BrezziDouglasMariniElement',object=mdemat.common.fem.element.BrezziDouglasMariniElement(r);
    case 'mdemat.common.fem.element.NedelecFirstElement',object=mdemat.common.fem.element.NedelecFirstElement(r);
    case 'mdemat.common.fem.element.NedelecSecondElement',object=mdemat.common.fem.element.NedelecSecondElement(r);
    otherwise,error('mdemat:persistence:UnsupportedRepresentation','A derived element requires its actual trusted instance.');
end
end
