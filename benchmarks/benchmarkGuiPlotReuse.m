function report=benchmarkGuiPlotReuse(options)
%BENCHMARKGUIPLOTREUSE Compare existing and cached native updates fairly.
%   Both routes reuse a single Figure, Axes, scalar artist, mesh and colorbar;
%   both receive identical actual sampled values and include exactly one
%   blocking drawnow per requested frame. Neither route times field sampling.
%   No performance threshold or mathematical speedup is asserted.
arguments
    options.resolution (1,1) double {mustBeInteger,mustBePositive} = 16
    options.frames (1,1) double {mustBeInteger,mustBePositive} = 12
    options.repeats (1,1) double {mustBeInteger,mustBePositive} = 3
    options.visible (1,1) string {mustBeMember(options.visible,["on","off"])} = "on"
end
style=mdemat.utils.visual.plotStyle(continuousColorScheme="iridescent", ...
    fontSize=12,axisLabelFontSize=15,titleFontSize=16,legendFontSize=12);
cases=struct([]);
for kind=["structured","unstructured"]
    mesh=mdemat.common.geometry.boxMesh([0,1,0,1],[options.resolution,options.resolution],type=kind,seed=11);
    referenceCell="quadrilateral";if kind=="unstructured",referenceCell="triangle";end
    space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement(referenceCell,1,conformity="L2"));
    result=mdemat.common.execution.exampleResult("parabolic","rendering",kind, ...
        solution=struct('Space',space,'U',space.fit(@(X)sin(2*pi*X(1,:)).*cos(2*pi*X(2,:))),'Time',0));
    % Freeze the historical benchmark's three-node display workload. The
    % application default is now degree-aware and may use more points; that
    % preview-quality change must not contaminate renderer-only comparisons.
    result.Details.DisplayResolution=3;
    views=mdemat.application.experiment.resultPresentation(result);
    descriptor=views.Views(find([views.Views.Kind]=="fem",1));
    base=mdemat.application.experiment.resultFrame(result,descriptor,maxPoints=100000);
    planFrames=cell(1,options.frames);sampling=zeros(1,options.frames);identity=sampling;
    previous=base;
    for frame=1:options.frames
        t=frame/options.frames;result.Solution.Time=t;
        result.Solution.U=space.fit(@(X)sin(2*pi*(X(1,:)-t)).*cos(2*pi*X(2,:)));
        value=mdemat.application.experiment.resultFrame(result,descriptor,maxPoints=100000,previous=previous,sequence=frame);
        assert(value.GeometryId==base.GeometryId,'mdemat:benchmark:Geometry','The sampled physical geometry changed.');
        sampling(frame)=value.Timings.SamplingSeconds;identity(frame)=value.Timings.GeometrySeconds;
        planFrames{frame}=value;previous=value;
    end
    oldSeconds=zeros(options.repeats,options.frames);newSeconds=oldSeconds;
    oldSubmit=oldSeconds;newSubmit=oldSeconds;oldFlush=oldSeconds;newFlush=oldSeconds;
    oldCounts=oldSeconds;newCounts=oldSeconds;oldTypes=cell(options.repeats,options.frames);newTypes=oldTypes;
    oldSetup=zeros(1,options.repeats);newSetup=oldSetup;
    for repeat=1:options.repeats
        % Alternate complete route order between repeats; do not run two
        % windows concurrently. Initial creation is separately recorded.
        if mod(repeat,2)==1,order=["existing","cached"];else,order=["cached","existing"];end
        for route=order
            if route=="existing"
                panel=struct('Mode',"2d",'Field',"Value",'ComponentId',1,'DatasetIds',"NUMERIC");
                session=mdemat.utils.visual.Visualizer(struct('Name',"resultView",'Size',[1,1],'Panels',panel), ...
                    visible=options.visible,style=style);
                cleanup=onCleanup(@()session.finalize(force=true));
                data=struct('NUMERIC',struct('Type','numeric','Data',struct('Value',base.Data.Samples)));
                clock=tic;session.render(data,drawMode="none");
                axes=session.Axes.resultView{1};figure=session.getFigure("resultView");
                grid(axes,'on');drawnow;oldSetup(repeat)=toc(clock);assets=ownedAssets(figure);
                for frame=1:options.frames
                    value=planFrames{frame};data.NUMERIC.Data.Value=value.Data.Samples;
                    clock=tic;session.render(data,drawMode="none");
                    axes.Title.String=plotTitle(value);axes.Title.Interpreter='none';
                    oldSubmit(repeat,frame)=toc(clock);flush=tic;drawnow;
                    oldFlush(repeat,frame)=toc(flush);oldSeconds(repeat,frame)=toc(clock);oldCounts(repeat,frame)=numel(findall(figure));
                    oldTypes{repeat,frame}=objectTypes(figure);assertField(axes,value.Data.Samples.Values);
                    assert(isequal(ownedAssets(figure),assets),'mdemat:benchmark:GraphicsLeak', ...
                        'Existing route replaced or leaked its explicit scientific resources.');
                end
                assertField(axes,value.Data.Samples.Values);
            else
                plot=mdemat.application.experiment.ResultPlot(visible=options.visible,style=style);
                cleanup=onCleanup(@()delete(plot));clock=tic;
                plot.update(base,drawMode="flush");newSetup(repeat)=toc(clock);figure=plot.Figure;assets=ownedAssets(figure);
                for frame=1:options.frames
                    value=planFrames{frame};before=plot.Statistics;clock=tic;plot.update(value,drawMode="flush");
                    newSubmit(repeat,frame)=plot.Statistics.RenderSeconds-before.RenderSeconds;
                    newFlush(repeat,frame)=plot.Statistics.FlushSeconds-before.FlushSeconds;
                    newSeconds(repeat,frame)=toc(clock);newCounts(repeat,frame)=numel(findall(figure));
                    newTypes{repeat,frame}=objectTypes(figure);
                    assertField(findall(figure,'Type','axes'),value.Data.Samples.Values);
                    assert(isequal(ownedAssets(figure),assets),'mdemat:benchmark:GraphicsLeak', ...
                        'Cached route replaced or leaked its explicit scientific resources.');
                end
                assertField(findall(figure,'Type','axes'),value.Data.Samples.Values);
                assert(plot.Statistics.GeometryBuilds==1&&plot.Statistics.ValueUpdates==options.frames, ...
                    'mdemat:benchmark:Reuse','Every requested frame must update the existing scalar field.');
            end
            clear cleanup
        end
    end
    entry=struct('MeshType',kind,'Cells',space.NMeshElements,'Points',numel(base.Data.Samples.Values), ...
        'SamplingSeconds',sampling,'GeometryIdentitySeconds',identity, ...
        'InitialSamplingSeconds',base.Timings.SamplingSeconds,'InitialGeometryIdentitySeconds',base.Timings.GeometrySeconds, ...
        'ExistingSetupSeconds',oldSetup,'CachedSetupSeconds',newSetup, ...
        'ExistingFrameSeconds',oldSeconds,'CachedFrameSeconds',newSeconds, ...
        'ExistingSubmitSeconds',oldSubmit,'CachedSubmitSeconds',newSubmit, ...
        'ExistingFlushSeconds',oldFlush,'CachedFlushSeconds',newFlush, ...
        'ExistingMedianSeconds',median(oldSeconds,'all'),'CachedMedianSeconds',median(newSeconds,'all'), ...
        'ObservedMedianRatio',median(oldSeconds,'all')/median(newSeconds,'all'), ...
        'ExistingGraphicsObjects',oldCounts,'CachedGraphicsObjects',newCounts, ...
        'ExistingGraphicsTypes',{oldTypes},'CachedGraphicsTypes',{newTypes},'OwnedResourcesRetained',true);
    if isempty(cases),cases=entry;else,cases(end+1)=entry;end %#ok<AGROW>
end
report=struct('Version','1.0.0','Schema','MdeMat.guiPlotReuseBenchmark','Release',version('-release'), ...
    'Computer',computer,'Visible',options.visible,'Resolution',options.resolution,'Frames',options.frames, ...
    'Repeats',options.repeats,'Cases',cases,'OraclesPassed',true, ...
    'Scope','Single native Figure and same sampled field/mesh/style in both routes; warm frame timing includes exactly one blocking drawnow. Scientific Figure/Axes/field/mesh/colorbar handles are asserted identical at every frame; raw full-Figure counts and object types are retained because native generated tick and toolbar objects can vary with limits. Existing Visualizer.render already reuses native artists; cached ResultPlot avoids repeated full dataset validation and binding discovery. Sampling and geometry comparison/hash timings are separate. No total PDE or process-peak-memory speedup claim.');
end
function text=plotTitle(frame)
text=string(frame.Title);if ~isempty(frame.Data.Time),text=text+" · t="+string(frame.Data.Time);end
end
function assertField(axes,expected)
artist=findall(axes,'Type','patch');if isempty(artist),artist=findall(axes,'Type','surface');end
assert(isscalar(artist),'mdemat:benchmark:Graphics','Exactly one scalar field artist is required.');
if isgraphics(artist,'patch'),actual=artist.FaceVertexCData;else,actual=artist.CData;end
assert(isequaln(actual(:),expected(:)),'mdemat:benchmark:Values','The displayed field differs from actual final samples.');
mesh=findall(axes,'Tag','MdeMatMesh');assert(isscalar(mesh));
assert(min(mesh.XData,[],'omitnan')==0&&max(mesh.XData,[],'omitnan')==1&& ...
    min(mesh.YData,[],'omitnan')==0&&max(mesh.YData,[],'omitnan')==1, ...
    'mdemat:benchmark:Mesh','The real mesh must cover the complete physical domain.');
end

function assets=ownedAssets(figure)
axes=findall(figure,'Type','axes');field=findall(axes,'Type','patch');
if isempty(field),field=findall(axes,'Type','surface');end
mesh=findall(axes,'Tag','MdeMatMesh');bar=findall(figure,'Type','colorbar');
assert(isscalar(axes)&&isscalar(field)&&isscalar(mesh)&&isscalar(bar), ...
    'mdemat:benchmark:GraphicsLeak','Each route must keep exactly one Figure/Axes/field/mesh/colorbar.');
assets={figure,axes,field,mesh,bar};
end
function counts=objectTypes(figure)
objects=findall(figure);types=arrayfun(@(object)string(object.Type),objects);
[names,~,groups]=unique(types);numbers=accumarray(groups,1);
counts=struct('Types',names(:).','Counts',numbers(:).');
end
