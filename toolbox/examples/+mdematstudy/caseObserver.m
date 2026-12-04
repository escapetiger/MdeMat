function [observer,live]=caseObserver(item,space,exact)
%CASEOBSERVER Observe only the explicitly selected primary accuracy solve.
% The study sets Plot only on its final primary case. Temporal controls and
% numerical references clear it, so they cannot create extra solution windows.
observer=[];live=[];
if ~isfield(item,'Plot')||~isequal(item.Plot,true),return;end
plan=mdemat.common.fem.interiorSamplingPlan(space, ...
    mdemat.utils.visual.samplingResolution(item.Degree),closedCells=true);
graph=space.Mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
mesh=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
live=mdematstudy.LiveField(true,@(value)sample(space,plan,mesh,value),string(item.Problem)+"_primary", ...
    item.Dimension,item.FinalTime,plotTimes=item.PlotTimes,reference=@(X,t)exact(t,X));
observer=@(event,value)live.update(event,value);
end
function samples=sample(space,plan,mesh,value)
values=mdemat.common.fem.sampleField(space,value.U,plan,valueLayout="fieldsFirst");
args={'coordinates',plan.Coordinates};
if isfield(plan,'Connectivity'),args=[args,{'connectivity',plan.Connectivity}];end
samples=mdemat.data.sample.fieldSamples(values,args{:});samples.Mesh=mesh;
end
