function frame=resultFrame(result,view,options)
%RESULTFRAME Sample one physical result into a plain native display record.
%   FRAME contains no State, Space, function handle or graphics object. Its
%   GeometryId binds every coordinate, cell/trace index and physical mesh
%   edge, rather than just an array size. Values and time do not change that
%   identity. The transport may store static Data geometry once per ID and
%   send only Values/X/Y/Time in later binary MAT messages.
%   Sampling retains every selected cell and independent DG traces through
%   resultViewData. PREVIOUS may be an unmodified earlier frame (or its
%   static transport geometry); equal full geometry reuses its content ID.
%   Timings separates physical sampling from geometry comparison/hash work.
%   A budget failure is explicit; no incomplete mesh is drawn. DATA is an
%   optional already sampled value used by the trusted live-capture boundary;
%   this function never invokes a reference callback. Complete reference
%   packets travel with values, not the reusable primary-field geometry.
arguments
    result (1,1) struct
    view (1,1) struct
    options.maxPoints (1,1) double {mustBeInteger,mustBeFinite,mustBeGreaterThanOrEqual(options.maxPoints,2)} = 12000
    options.sequence (1,1) double {mustBeInteger,mustBeFinite,mustBeNonnegative} = 0
    options.previous (1,1) struct = struct()
    options.data (1,1) struct = struct()
end
sampling=tic;
data=options.data;
if isempty(fieldnames(data))
    data=mdemat.application.experiment.resultViewData(result,view,maxPoints=options.maxPoints);
else
    assert(mdemat.utils.base.isPlainValue(data)&&all(isfield(data,{'Samples','X','Y','Time','Phase','Stem','Note'})), ...
        'mdemat:experiment:ResultFrame','Pre-sampled display data must be one complete plain numerical record.');
end
samplingSeconds=toc(sampling);identity=tic;geometry=frameGeometry(string(view.Kind),data);
previous=options.previous;reused=false;
if all(isfield(previous,{'Kind','GeometryId','Data'}))&&isstruct(previous.Data)&&isscalar(previous.Data)&& ...
        all(isfield(previous.Data,{'Samples','Phase','Stem'}))&& ...
        isequaln(frameGeometry(string(previous.Kind),previous.Data),geometry)&& ...
        (ischar(previous.GeometryId)||isstring(previous.GeometryId)&&isscalar(previous.GeometryId))&& ...
        ~isempty(regexp(char(previous.GeometryId),'^[a-f0-9]{64}$','once'))
    geometryId=string(previous.GeometryId);reused=true;
else
    geometryId=geometryIdentity(geometry);
end
identitySeconds=toc(identity);
seriesKey="";
if isfield(view,'SeriesKey')
    assert((ischar(view.SeriesKey)||isstring(view.SeriesKey))&& ...
        isscalar(string(view.SeriesKey))&&~ismissing(string(view.SeriesKey)), ...
        'mdemat:experiment:ResultView','A series style key must be scalar text.');
    seriesKey=string(view.SeriesKey);
end
frame=struct('Schema','MdeMat.resultFrame','Version','1.0.0','Sequence',options.sequence, ...
    'ViewId',string(view.Id),'Title',string(view.Title),'Kind',string(view.Kind), ...
    'SeriesKey',seriesKey, ...
    'Note',string(data.Note),'GeometryId',geometryId,'Data',data, ...
    'Timings',struct('SamplingSeconds',samplingSeconds,'GeometrySeconds',identitySeconds,'GeometryReused',reused));
end

function geometry=frameGeometry(kind,data)
geometry=struct('Kind',kind,'Phase',data.Phase,'Stem',data.Stem,'Samples',[]);
if ~isempty(data.Samples)
    geometry.Samples=data.Samples;
    if isfield(geometry.Samples,'Values'),geometry.Samples=rmfield(geometry.Samples,'Values');end
end
end

function digest=geometryIdentity(value)
% Reuse the public exact native-array hash. Header tags delimit containers,
% field names, numeric classes and shapes without undocumented serialization.
algorithm=java.security.MessageDigest.getInstance('SHA-256');
append(value);
digest=string(reshape(lower(dec2hex(typecast(algorithm.digest(),'uint8'),2)).',1,[]));
    function append(item)
        if isnumeric(item)
            text("numeric:"+string(mdemat.utils.base.hash(item)));
        elseif islogical(item)
            text("logical:"+string(mdemat.utils.base.hash(uint8(item))));
        elseif ischar(item)||isstring(item)
            assert(ischar(item)||isscalar(item),'mdemat:experiment:FrameGeometry','Geometry labels must be scalar.');
            text("text:"+string(item));
        elseif iscell(item)
            text("cell:"+join(string(size(item)),','));
            for index=1:numel(item),append(item{index});end
        elseif isstruct(item)&&isscalar(item)
            names=sort(fieldnames(item));text("struct:"+string(numel(names)));
            for index=1:numel(names),text(string(names{index}));append(item.(names{index}));end
        else
            error('mdemat:experiment:FrameGeometry','Display geometry must contain only ordinary numeric data.');
        end
    end
    function text(item)
        bytes=unicode2native(char(item),'UTF-8');
        prefix=typecast(uint64(numel(bytes)),'uint8');
        algorithm.update(prefix);algorithm.update(bytes);
    end
end
