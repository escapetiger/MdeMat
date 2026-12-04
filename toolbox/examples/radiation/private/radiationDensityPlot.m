function artist=radiationDensityPlot(ax,state,style)
%RADIATIONDENSITYPLOT Display the physical density on independent closed cells.
%   The plotted moment is reconstructed at every display node, preserving
%   high-order variation and both DG traces. Diagnostic/error quadrature is
%   independent of this preview. The default styling matches retained GUI
%   views; callers can still supply an explicit plotStyle value.
arguments
    ax (1,1) matlab.graphics.axis.Axes
    state (1,1) mdemat.application.radiation.MacroMicroState
    style (1,1) struct=mdemat.utils.visual.plotStyle()
end
space=state.XDisc;
plan=mdemat.common.fem.interiorSamplingPlan(space, ...
    mdemat.utils.visual.samplingResolution(space.Element.Degree),closedCells=true);
values=reshape(state.density(plan.Nodes,EI=plan.Elements),1,[]);
samples=mdemat.data.sample.fieldSamples(values,coordinates=plan.Coordinates, ...
    connectivity=plan.Connectivity);
graph=space.Mesh.graphify();
if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
samples.Mesh=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
datasets=struct('NUMERIC',struct('Type','numeric','Data',struct('Density',samples)));
artists=mdemat.utils.visual.plotField(ax,datasets,"Density",1,mode="2d",style=style);
artist=artists(isgraphics(artists,'patch'));
set(artist,'Tag','MdeMatRadiationDensity');
end
