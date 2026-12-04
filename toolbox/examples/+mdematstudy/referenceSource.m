function source=referenceSource(reference,options)
%REFERENCESOURCE Register an example's known physical reference for previews.
% The callback is owned by this executing source, never serialized into a
% saved result. Use captureReferenceResult(source=source) before returning to
% retain ordinary numerical samples for later portable postprocessing.
arguments
    reference function_handle
    options.fields (1,:) string = ["U","Values"]
    options.label (1,1) string = "Analytic reference"
    options.kind (1,1) string {mustBeMember(options.kind,["analytic","semidiscrete","numerical","quadrature","estimate"])} = "analytic"
    options.style (1,1) struct = struct()
end
source=struct('Fields',options.fields,'Label',options.label,'Kind',options.kind, ...
    'Style',options.style,'Sample',@(request)sample(reference,request));
control=mdemat.common.execution.currentControl();
if ~isempty(control),control.addVisualization('ReferenceSampler',source);end
end
function values=sample(reference,request)
if isempty(request.Samples),coordinates=reshape(request.X,1,[]);
elseif isfield(request.Samples,'Coordinates'),coordinates=request.Samples.Coordinates;
else
    axes=request.Samples.Axes;points=cell(size(axes));[points{:}]=ndgrid(axes{:});
    coordinates=zeros(numel(axes),numel(points{1}));
    for k=1:numel(axes),coordinates(k,:)=points{k}(:).';end
end
values=mdemat.custom.execution.previewReferenceValues(reference,coordinates,request.Time);
if request.Transform=="weightedSum"
    assert(iscolumn(request.Weights)&&size(values,1)==numel(request.Weights), ...
        'mdemat:example:ReferenceWeights','Reference density uses the actual saved positive velocity weights.');
    values=request.Weights.'*values;
end
end
