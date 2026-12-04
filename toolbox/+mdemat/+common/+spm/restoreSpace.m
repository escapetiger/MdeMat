function object=restoreSpace(description,options)
%RESTORESPACE Restore builtin records or an explicit trusted method prototype.
arguments
    description (1,1) struct
    options.prototype = []
end
try
    validateEnvelope(description);
    data=description.data;
    switch description.type
        case 'space.spectral-method'
            fields(data,{'basis','domain','measure','projection','mass','design','representation','reduction','autoMass','autoDesign','identity'});
            prototype=options.prototype;
            if isempty(prototype)||~isscalar(prototype)||~isa(prototype,'mdemat.common.spm.SpectralSpace')
                error('mdemat:persistence:PrototypeRequired','A custom spectral algorithm needs an explicit trusted prototype.');
            end
            if ~isequaln(prototype.algorithmIdentity(),data.identity)
                error('mdemat:persistence:PrototypeMismatch','Spectral class, version or coefficient-method configuration differs.');
            end
            if ~isequaln(mdemat.data.function.describeRepresentation(prototype.Basis),data.basis)|| ...
                    ~isequaln(domainDescription(prototype.Domain),data.domain)|| ...
                    ~isequaln(prototype.Measure,data.measure)|| ...
                    ~isequal(prototype.RepresentationType,data.representation)||~isequal(prototype.DimReduction,data.reduction)
                error('mdemat:persistence:PrototypeMismatch','Prototype basis, domain, measure or coordinate definition differs.');
            end
            validatePolicy(data);object=prototype.copy();
            projection=restoreProjection(data.projection,prototype.Projection);
            object.restoreNumericalState(projection,data.mass,data.design, ...
                struct('AutoMass',data.autoMass,'AutoDesign',data.autoDesign));
        case 'space.spectral-global'
            if description.schemaVersion>=2
                expected={'basis','domain','measure','projection','mass','design','representation','reduction'};
                if description.schemaVersion==3,expected=[expected,{'autoMass','autoDesign'}];end
                fields(data,expected);
                basis=mdemat.data.function.restoreRepresentation(data.basis);
                mass=data.mass;design=data.design;representation=data.representation;
            else
                fields(data,{'basis','domain','measure','projection','approximator','reduction'});
                a=mdemat.internal.restoreCoefficientDefinition(data.approximator);
                if ~isequal(data.basis,mdemat.data.function.describeRepresentation(a.Basis)),invalid('Basis and coefficient definitions disagree.');end
                basis=a.Basis;mass=a.Mass;design=a.Design;representation=a.RepresentationType;
            end
            if description.schemaVersion==3
                if ~islogical(data.autoMass)||~isscalar(data.autoMass)||~islogical(data.autoDesign)||~isscalar(data.autoDesign)
                    invalid('Automatic coefficient policies must be scalar logical values.');
                end
                if data.autoMass,mass="auto";end
                if data.autoDesign,design="auto";end
            end
            projectionPrototype=[];
            if ~isempty(options.prototype)
                if ~strcmp(class(options.prototype),'mdemat.common.spm.SpectralSpace') %#ok<STISA> Old schemas never downgrade a derived algorithm.
                    invalid('An old builtin record requires the exact builtin prototype.');
                end
                projectionPrototype=options.prototype.Projection;
            end
            object=mdemat.common.spm.SpectralSpace(basis,restoreDomain(data.domain), ...
                data.measure,restoreProjection(data.projection,projectionPrototype),mass=mass,design=design,representation=representation,reduction=data.reduction);
            if description.schemaVersion==3&& ...
                    (~isequaln(object.Mass,data.mass)||~isequaln(object.Design,data.design))
                invalid('Stored operators disagree with the declared automatic projection policy.');
            end
        case 'space.spectral'
            fields(data,{'element'});
            object=legacyElement(data.element);
        case {'element.l2-orthotope','element.l2-sphere','element.l2'}
            object=legacyElement(description);
        case 'quadrature.hermite-physical'
            fields(data,{'dimensions','order','temperature'});
            object=mdemat.common.spm.HermiteProjection(data.dimensions,data.order,data.temperature);

        otherwise
            error('mdemat:persistence:UnsupportedTag','Unknown spectral tag: %s.',description.type);
    end
catch exception
    if startsWith(exception.identifier,'mdemat:persistence:'), rethrow(exception); end
    failure=MException('mdemat:persistence:InvalidDescriptor','Spectral reconstruction failed.');
    throwAsCaller(addCause(failure,exception));
end
end
function object=legacyElement(description)
fields(description,{'schemaVersion','type','data'});
if ~ischar(description.type)||~isrow(description.type)||~valueTree(description)
    invalid('Invalid legacy spectral descriptor envelope.');
end
tag=description.type; data=description.data;
allowed={'element.base','element.l2','element.h1','element.broken', ...
    'element.l2-orthotope','element.l2-sphere','element.broken-orthotope'};
if ~ismember(tag,allowed)
    error('mdemat:persistence:UnsupportedTag','Unsupported legacy global-expansion element.');
end
validateEnvelope(description);
expected={'geometry','approximator'}; projection=[];
if ~strcmp(tag,'element.base'), expected{end+1}='volume'; end
hasFlux=ismember(tag,{'element.broken','element.broken-orthotope'});
if hasFlux, expected{end+1}='flux'; end
if strcmp(tag,'element.l2-sphere'), expected{end+1}='reduction'; end
fields(data,expected); approximation=mdemat.internal.restoreCoefficientDefinition(data.approximator);
if strcmp(tag,'element.l2-sphere') && strcmp(approximation.RepresentationType,'nodal')
    error('mdemat:persistence:UnsupportedTag','Native angular samples must be restored by their custom owner.');
end
if isfield(data,'volume'), projection=restoreProjection(data.volume); end
if hasFlux
    if ~iscell(data.flux), invalid('Legacy face rules must be a cell array.'); end
    % Validate discarded local trace metadata before importing the global
    % basis/Gram expansion. This does not advertise global trace semantics.
    for k=1:numel(data.flux), restoreProjection(data.flux{k}); end
end
reduction=''; if isfield(data,'reduction'), reduction=data.reduction; end
object=mdemat.common.spm.SpectralSpace(approximation.Basis,mdemat.data.geometry.restoreRepresentation(data.geometry), ...
    struct('Kind','legacy-explicit-quadrature'),projection, ...
    mass=approximation.Mass,design=approximation.Design,representation=approximation.RepresentationType,reduction=reduction);
end
function object=restoreProjection(description,prototype)
if nargin<2,prototype=[];end
if isequal(description,struct('schemaVersion',1,'type','space.empty','data',struct()))
    object=[];
elseif isstruct(description)&&isfield(description,'type')&&strcmp(description.type,'quadrature.hermite-physical')
    object=mdemat.common.spm.restoreSpace(description);
else
    object=mdemat.common.integrate.restoreRepresentation(description,prototype=prototype);
end
end
function validateEnvelope(description)
fields(description,{'schemaVersion','type','data'});
if ~(isequal(description.schemaVersion,1)||ismember(description.schemaVersion,[2,3])&&isequal(description.type,'space.spectral-global')) || ~ischar(description.type) || ~isrow(description.type) || ~valueTree(description)
    invalid('Invalid spectral descriptor envelope.');
end
end
function fields(value,expected)
if ~isstruct(value) || ~isscalar(value) || ~isequal(sort(fieldnames(value)),sort(expected(:)))
    invalid('Descriptor fields do not match the registered schema.');
end
end
function invalid(message), error('mdemat:persistence:InvalidDescriptor','%s',message); end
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

function domain=restoreDomain(description)
if isequal(description,struct('schemaVersion',1,'type','space.empty','data',struct())),domain=[];
else,domain=mdemat.data.geometry.restoreRepresentation(description);end
end

function description=domainDescription(domain)
if isempty(domain),description=struct('schemaVersion',1,'type','space.empty','data',struct());
else,description=mdemat.data.geometry.describeRepresentation(domain);end
end
function validatePolicy(data)
if ~islogical(data.autoMass)||~isscalar(data.autoMass)||~islogical(data.autoDesign)||~isscalar(data.autoDesign)
    invalid('Automatic coefficient policies must be scalar logical values.');
end
end
