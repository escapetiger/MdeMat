function report=benchmarkRealtimeRendering(options)
%BENCHMARKREALTIMERENDERING Separate setup, complete frames and numeric sampling.
%   Run old and new source in fresh MATLAB processes, serially, with identical
%   options. No timing assertion is imposed. Every frame changes every value;
%   drawnow is included in FrameSeconds, and the explicit final draw is timed
%   separately. The benchmark works with the pre-optimization Visualizer API.
arguments
    options.resolution (1,1) double {mustBeInteger,mustBePositive}=16
    options.frames (1,1) double {mustBeInteger,mustBePositive}=12
    options.repeats (1,1) double {mustBeInteger,mustBePositive}=3
    options.visible (1,1) string {mustBeMember(options.visible,["on","off"])}="on"
end
cases=struct([]);
for kind=["structured","unstructured"]
    n=options.resolution;
    if kind=="structured"
        mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1],[n,n]);
        element=mdemat.common.fem.orthotopeExpansion(2,1,representation="nodal");
    else
        [x,y]=ndgrid(linspace(0,1,n+1)); vertices=[x(:),y(:)];
        ids=reshape(1:(n+1)^2,n+1,n+1);a=ids(1:end-1,1:end-1);
        b=ids(2:end,1:end-1);c=ids(1:end-1,2:end);d=ids(2:end,2:end);
        mesh=mdemat.data.mesh.Triangulation(vertices,[a(:),b(:),c(:);b(:),d(:),c(:)]);
        element=mdemat.common.fem.modalElement("triangle",1);
    end
    space=mdemat.common.fem.Space(mesh,element);
    sampling=zeros(1,options.repeats);setup=sampling;flush=sampling;
    frames=zeros(options.repeats,options.frames); artists=zeros(size(frames));
    for repeat=1:options.repeats
        clock=tic;plan=mdemat.common.fem.interiorSamplingPlan(space,3);
        sampling(repeat)=toc(clock);
        coordinates=plan.Coordinates(:,plan.Permutation);
        values=sin(2*pi*coordinates(1,:)).*cos(2*pi*coordinates(2,:));
        if isfield(plan,'Axes')
            view=mdemat.data.sample.fieldSamples(values,axes=plan.Axes);
        else
            view=mdemat.data.sample.fieldSamples(values,coordinates=coordinates,connectivity=plan.Connectivity);
        end
        data.NUMERIC=struct('Type','numeric','Data',struct('U',view));
        data.EXACT=struct('Type','exact','Data',struct('U',view));
        panel=struct('Mode','2d','Field','U','ComponentId',1,'DatasetIds',["NUMERIC","EXACT"]);
        layout=struct('Name','fields','Size',[1,2],'Panels',panel);
        session=mdemat.utils.visual.Visualizer(layout,visible=options.visible);
        guard=onCleanup(@()session.finalize(force=true));
        clock=tic;session.render(data,time=0);setup(repeat)=toc(clock);
        axes=session.Axes.fields{1};
        % One static physical mesh layer in both old and new implementations.
        topology=mesh.topology();edges=vertcat(topology.Entities{2}.VertexIds);
        points=topology.Vertices;
        xx=[reshape(points(1,edges.'),2,[]);nan(1,size(edges,1))];
        yy=[reshape(points(2,edges.'),2,[]);nan(1,size(edges,1))];
        for ax=axes(:).',line(ax,xx(:),yy(:),zeros(numel(xx),1),'Color',[.25,.25,.25],'HandleVisibility','off');end
        drawnow;
        for frame=1:options.frames
            phase=frame/options.frames;
            data.NUMERIC.Data.U.Values=sin(2*pi*(coordinates(1,:)-phase)).*cos(2*pi*coordinates(2,:));
            data.EXACT.Data.U.Values=data.NUMERIC.Data.U.Values;
            clock=tic;session.render(data,time=phase);drawnow;frames(repeat,frame)=toc(clock);
            artists(repeat,frame)=numel(findall(session.getFigure('fields')));
        end
        clock=tic;drawnow;flush(repeat)=toc(clock);
        expected=data.NUMERIC.Data.U.Values(:);
        actual=findall(axes(1),'Type','surface');
        if isempty(actual),actual=findall(axes(1),'Type','patch');end
        assert(isscalar(actual),'mdemat:benchmark:RenderingArtists','Exactly one scalar field artist per panel.');
        if isprop(actual,'FaceVertexCData'),observed=actual.FaceVertexCData;else,observed=actual.CData;end
        assert(isequal(observed(:),expected),'mdemat:benchmark:RenderingValues','The final frame must contain the actual final values.');
        clear guard
    end
    entry=struct('Name',kind,'Points',size(coordinates,2),'Cells',mesh.NElements, ...
        'SetupSeconds',setup,'FrameSeconds',frames,'FinalFlushSeconds',flush, ...
        'SamplingPlanSeconds',sampling,'GraphicsObjectCounts',artists);
    if isempty(cases),cases=entry;else,cases(end+1)=entry;end %#ok<AGROW>
end
report=struct('Schema','MdeMat.realtimeRenderingBenchmark','Release',version('-release'), ...
    'Visible',options.visible,'Resolution',options.resolution,'Frames',options.frames, ...
    'Repeats',options.repeats,'Cases',cases,'OraclesPassed',true, ...
    'Scope','Full session.render calls plus a blocking drawnow for every requested frame; initial setup and static mesh creation excluded from repeated frame timing. SamplingPlanSeconds measures plan construction, not field reconstruction. No claim about process peak memory or full PDE throughput.');
end
