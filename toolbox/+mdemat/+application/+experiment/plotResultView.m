function output=plotResultView(result,view,options)
%PLOTRESULTVIEW Draw one retained scientific view using the live renderer.
%   Physical sampling, component selection, DG traces, curve scales and
%   graphics are identical to the live resultFrame/ResultPlot path. No
%   numerical method is called. Each invocation owns one independent Figure.
%   The Figure retains its OWNER, so a normal no-output plotting call or a
%   UI button callback leaves the plot visible. OWNER is also returned for
%   explicit update/close/export operations. SESSION remains the underlying
%   Visualizer for existing spatial callers. Delete OWNER to release it.
arguments
    result (1,1) struct
    view (1,1) struct
    options.visible (1,1) string {mustBeMember(options.visible,["on","off"])} = string(get(groot,'DefaultFigureVisible'))
    options.maxPoints (1,1) double {mustBeInteger,mustBeFinite,mustBeGreaterThanOrEqual(options.maxPoints,2)} = 200000
end
frame=mdemat.application.experiment.resultFrame(result,view,maxPoints=options.maxPoints);
owner=mdemat.application.experiment.ResultPlot(visible=options.visible);
try
    owner.update(frame,drawMode="flush");
catch failure
    delete(owner);rethrow(failure);
end
output=struct('Figures',owner.Figures,'Session',owner.Session,'Owner',owner, ...
    'Note',string(frame.Data.Note),'Points',owner.Points);
end
