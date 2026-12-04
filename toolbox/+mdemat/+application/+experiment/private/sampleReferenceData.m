function data=sampleReferenceData(result,view,data,source)
%SAMPLEREFERENCEDATA Sample an explicitly registered live producer only.
% The callback belongs to the active numerical execution, never a saved
% result. It receives the already selected physical coordinates and time;
% neither an imported callback nor an example name is evaluated here.
control=mdemat.common.execution.currentControl();
if nargin<4
    if isempty(control)||~isfield(control.Visualization,'ReferenceSampler'),return;end
    source=control.Visualization.ReferenceSampler;
end
if isempty(source),return;end
assert(isstruct(source)&&isscalar(source)&&all(isfield(source,{'Fields','Label','Kind','Sample'}))&& ...
    isa(source.Sample,'function_handle')&&isscalar(source.Sample), ...
    'mdemat:experiment:ReferenceSource','An active producer must explicitly declare its reference sampler.');
if ~ismember(string(view.Field),string(source.Fields)),return;end
request=struct('Samples',data.Samples,'X',data.X,'Y',data.Y,'Time',data.Time, ...
    'Field',string(view.Field),'Component',view.Component,'Index',view.Index, ...
    'Velocity',[],'Weights',[],'Transform',"value",'ViewId',string(view.Id),'State',result.State);
if isfield(view,'Velocity'),request.Velocity=view.Velocity;end
if isfield(view,'Weights'),request.Weights=view.Weights;end
if isfield(view,'Transform'),request.Transform=string(view.Transform);end
answer=source.Sample(request);
if isempty(answer),return;end
packet=struct('Id',string(view.Id)+":reference",'Label',string(source.Label), ...
    'Kind',string(source.Kind),'Time',data.Time,'Samples',[],'X',[],'Y',[], ...
    'TargetViewId',string(view.Id),'Style',struct(),'NumericStyle',struct());
if isfield(source,'Style'),packet.Style=source.Style;end
if isfield(source,'NumericStyle'),packet.NumericStyle=source.NumericStyle;end
if isnumeric(answer)
    packet=withValues(packet,answer,data,view.Component);
else
    assert(isstruct(answer)&&isscalar(answer)&&mdemat.utils.base.isPlainValue(answer), ...
        'mdemat:experiment:ReferenceSource','A reference capture must return numerical values or one plain record.');
    for key=["Id","Label","Kind","Time","Samples","X","Y","Style","NumericStyle"]
        if isfield(answer,key),packet.(key)=answer.(key);end
    end
    if isfield(answer,'Values'),packet=withValues(packet,answer.Values,data,view.Component);end
end
assert(ismember(string(packet.Kind),["analytic","semidiscrete","numerical","quadrature","estimate"]), ...
    'mdemat:experiment:ReferenceSource','A reference must declare its mathematical provenance.');
assert(matchingTime(packet.Time,data.Time), ...
    'mdemat:experiment:ReferenceTime','A reference at another physical time cannot accompany this accepted result.');
if ~isfield(data,'References'),data.References=packet([]);end
index=find(string({data.References.Id})==string(packet.Id),1);
if isempty(index),data.References(end+1)=packet;else,data.References(index)=packet;end
if ~isempty(control),control.addVisualization('LastReference',packet);end
end

function packet=withValues(packet,values,data,component)
count=numel(data.X);if ~isempty(data.Samples),count=size(data.Samples.Values,2);end
assert(isnumeric(values)&&all(isfinite(values),'all'), ...
    'mdemat:experiment:ReferenceValues','Reference values must be finite numerical samples.');
if isvector(values)&&numel(values)==count
    values=reshape(values,1,[]);
elseif isscalar(values)
    values=repmat(values,1,count);
elseif ismatrix(values)&&size(values,2)==count&&component<=size(values,1)
    values=values(component,:);
else
    error('mdemat:experiment:ReferenceValues','The reference must identify values at its actual requested coordinates.');
end
if ~isempty(data.Samples)
    packet.Samples=data.Samples;packet.Samples.Values=values;packet.Samples.ComponentIds=1;
else
    packet.X=data.X;packet.Y=values;
end
end
function yes=matchingTime(a,b)
yes=isempty(a)&&isempty(b);
if isnumeric(a)&&isreal(a)&&isscalar(a)&&isfinite(a)&& ...
        isnumeric(b)&&isreal(b)&&isscalar(b)&&isfinite(b)
    if a==0||b==0
        yes=a==b;
    else
        yes=abs(a-b)<=32*eps(max([abs(a),abs(b)]));
    end
end
end
