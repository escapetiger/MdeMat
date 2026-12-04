function element=restoreElement(description)
%RESTOREELEMENT Restore a characteristic workspace through its numeric owner.
arguments
    description (1,1) struct
end
if ~plain(description)||~isequal(sort(fieldnames(description)),{'data';'schemaVersion';'type'})|| ...
        ~isequal(description.type,'element.sl-orthotope')||~isstruct(description.data)||~isscalar(description.data)
    error('mdemat:persistence:InvalidDescriptor','Invalid characteristic element descriptor.');
end
try
    data=description.data;
    if isequal(description.schemaVersion,2)
        fields(data,{'referenceElement'});reference=mdemat.common.fem.restoreSpace(data.referenceElement);
    elseif isequal(description.schemaVersion,1)
        fields(data,{'geometry','approximator','volume','flux'});
        if ~iscell(data.flux),invalid('Face records must be a cell array.');end
        flux=cellfun(@mdemat.common.integrate.restoreRepresentation,data.flux,UniformOutput=false);
        a=mdemat.internal.restoreCoefficientDefinition(data.approximator);
        reference=mdemat.common.fem.Element(mdemat.data.geometry.restoreRepresentation(data.geometry),a.Basis, ...
            mdemat.common.integrate.restoreRepresentation(data.volume),[flux{:}], ...
            representation=a.RepresentationType,mass=a.Mass,design=a.Design);
    else
        invalid('Unsupported characteristic workspace version.');
    end
    element=mdemat.custom.sldg.CharacteristicElement(reference);
catch exception
    if startsWith(exception.identifier,'mdemat:persistence:'),rethrow(exception);end
    failure=MException('mdemat:persistence:InvalidDescriptor','Characteristic reconstruction failed.');
    throwAsCaller(addCause(failure,exception));
end
end
function fields(value,names)
if ~isequal(sort(fieldnames(value)),sort(names(:))),invalid('Unexpected characteristic record fields.');end
end
function invalid(message),error('mdemat:persistence:InvalidDescriptor','%s',message);end
function result=plain(value)
if ismember(class(value),{'double','single','logical','char','string','int8','uint8','int16','uint16','int32','uint32','int64','uint64'}),result=true;
elseif iscell(value),result=all(cellfun(@plain,value),'all');
elseif isstruct(value),result=all(cellfun(@plain,struct2cell(value)),'all');
else,result=false;end
end
