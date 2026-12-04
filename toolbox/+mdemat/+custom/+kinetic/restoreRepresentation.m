function object=restoreRepresentation(description,options)
%RESTOREREPRESENTATION Restore custom representations without saved constructors.
arguments
    description (1,1) struct
    options.prototype = []
end
try
    envelope(description); data=description.data;prototype=options.prototype;
    switch description.type
        case 'space.empty'
            fields(data,{}); object=[];
        case 'space.sum'
            fields(data,{'lhs','rhs','lhsWeight','rhsWeight'});
            object=mdemat.custom.kinetic.WeightedSumSpace(part(data.lhs,childPrototype(prototype,'Lhs')),part(data.rhs,childPrototype(prototype,'Rhs')), ...
                lhsWeight=data.lhsWeight,rhsWeight=data.rhsWeight);
        case 'space.scaled-global'
            fields(data,{'space','scales'});
            object=mdemat.custom.kinetic.ScaledAffineSpace(part(data.space,childPrototype(prototype,'Space')),data.scales);
        case {'space.affine','space.scaled'}
            expected={'element'};
            if strcmp(description.type,'space.scaled'), expected{end+1}='scales'; end
            fields(data,expected); scales=[];
            if isfield(data,'scales'), scales=data.scales; end
            old=struct('schemaVersion',1,'type','space.spectral','data',struct('element',data.element));
            object=mdemat.custom.kinetic.ScaledAffineSpace(part(old),scales);
        case 'space.angular-samples'
            if description.schemaVersion>=2
                expected={'basis','domain','projection','mass','design','reduction'};
                if description.schemaVersion==3,expected=[expected,{'autoMass','autoDesign'}];end
                fields(data,expected);
                basis=mdemat.data.function.restoreRepresentation(data.basis);mass=data.mass;design=data.design;
            else
                fields(data,{'basis','domain','projection','approximator','reduction'});
                a=mdemat.internal.restoreCoefficientDefinition(data.approximator);
                if ~strcmp(a.RepresentationType,'nodal')||~isequal(data.basis,mdemat.data.function.describeRepresentation(a.Basis))
                    invalid('Native-node basis and coefficient definitions disagree.');
                end
                basis=a.Basis;mass=a.Mass;design=a.Design;
            end
            if description.schemaVersion==3
                if ~islogical(data.autoMass)||~isscalar(data.autoMass)||~islogical(data.autoDesign)||~isscalar(data.autoDesign)
                    invalid('Automatic native-sample policies must be scalar logical values.');
                end
                if data.autoMass,mass="auto";end
                if data.autoDesign,design="auto";end
            end
            object=mdemat.custom.kinetic.AngularSampleSpace(basis, ...
                mdemat.data.geometry.restoreRepresentation(data.domain),mdemat.common.integrate.restoreRepresentation(data.projection), ...
                data.reduction,mass=mass,design=design);
            if description.schemaVersion==3&&(~isequaln(object.Mass,data.mass)||~isequaln(object.Design,data.design))
                invalid('Automatic native-sample operators disagree with their projection.');
            end
        case 'space.spectral'
            fields(data,{'element'}); element=data.element; envelope(element);
            if strcmp(element.type,'element.sl-orthotope')
                context=mdemat.custom.sldg.restoreElement(element);local=context.ReferenceElement;
                object=mdemat.common.spm.SpectralSpace(local.Basis,local.Geometry, ...
                    struct('Kind','legacy-explicit-quadrature'),local.Volume,mass=local.Mass,design=local.Design,representation=local.RepresentationType);
            else
                object=nativeElement(element);
            end
        case 'element.l2-sphere'
            object=nativeElement(description);
        otherwise
            error('mdemat:persistence:UnsupportedTag','Unknown kinetic representation tag.');
    end
catch exception
    if startsWith(exception.identifier,'mdemat:persistence:'), rethrow(exception); end
    failure=MException('mdemat:persistence:InvalidDescriptor','Kinetic reconstruction failed.');
    throwAsCaller(addCause(failure,exception));
end
end
function object=part(description,prototype)
if nargin<2,prototype=[];end
envelope(description);
if ismember(description.type,{'space.spectral-global','space.spectral-method'}) || ...
        strcmp(description.type,'space.spectral') && ~isCustomLegacy(description)
    object=mdemat.common.spm.restoreSpace(description,prototype=prototype);
else
    object=mdemat.custom.kinetic.restoreRepresentation(description,prototype=prototype);
end
end
function result=isCustomLegacy(description)
fields(description.data,{'element'}); element=description.data.element; envelope(element);
result=strcmp(element.type,'element.sl-orthotope') || ...
    strcmp(element.type,'element.l2-sphere') && isfield(element.data,'approximator') && ...
    isstruct(element.data.approximator) && isfield(element.data.approximator,'type') && ...
    strcmp(element.data.approximator.type,'approximation.nodal');
end
function object=nativeElement(element)
envelope(element);
fields(element.data,{'geometry','approximator','volume','reduction'});
if ~strcmp(element.type,'element.l2-sphere') || ...
        ~strcmp(element.data.approximator.type,'approximation.nodal')
    error('mdemat:persistence:UnsupportedTag','This legacy element is not native angular samples.');
end
approximation=mdemat.internal.restoreCoefficientDefinition(element.data.approximator);
object=mdemat.custom.kinetic.AngularSampleSpace(approximation.Basis, ...
    mdemat.data.geometry.restoreRepresentation(element.data.geometry),mdemat.common.integrate.restoreRepresentation(element.data.volume), ...
    element.data.reduction,mass=approximation.Mass,design=approximation.Design);
end
function envelope(value)
fields(value,{'schemaVersion','type','data'});
validVersion=isequal(value.schemaVersion,1)||(isequal(value.schemaVersion,2)&&ismember(value.type,{'element.sl-orthotope','space.angular-samples','space.spectral-global'}))|| ...
    (isequal(value.schemaVersion,3)&&ismember(value.type,{'space.angular-samples','space.spectral-global'}));
if ~validVersion || ~ischar(value.type) || ~isrow(value.type) || ~plain(value)
    invalid('Invalid custom representation envelope.');
end
end
function fields(value,expected)
if ~isstruct(value) || ~isscalar(value) || ~isequal(sort(fieldnames(value)),sort(expected(:)))
    invalid('Descriptor fields do not match the registered schema.');
end
end
function invalid(message), error('mdemat:persistence:InvalidDescriptor','%s',message); end
function result=plain(value)
if ismember(class(value),{'double','single','logical','char','string','int8','uint8','int16','uint16','int32','uint32','int64','uint64'})
    result=true;
elseif iscell(value)
    result=all(cellfun(@plain,value),'all');
elseif isstruct(value)
    result=all(cellfun(@plain,struct2cell(value)),'all');
else
    result=false;
end
end

function child=childPrototype(prototype,name)
child=[];
if ~isempty(prototype)&&isscalar(prototype)&&isprop(prototype,name),child=prototype.(name);end
end
