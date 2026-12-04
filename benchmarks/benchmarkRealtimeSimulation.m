function report=benchmarkRealtimeSimulation(options)
%BENCHMARKREALTIMESIMULATION Compare observations on one fixed 2-D PDE solve.
%   The numerical mesh, degree, initial values, time method and accepted
%   endpoints are identical in all modes. No new observation option is used,
%   so this helper also runs against the source before the rendering change.
%   Real-time mode deliberately compares the default observation policies;
%   explicitTimes compares the same complete scientific frame set.
arguments
    options.resolution (1,1) double {mustBeInteger,mustBePositive}=8
    options.steps (1,1) double {mustBeInteger,mustBePositive}=20
    options.repeats (1,1) double {mustBeInteger,mustBePositive}=3
    options.visible (1,1) string {mustBeMember(options.visible,["on","off"])}="on"
end
dt=1/512;final=options.steps*dt;times=linspace(0,final,5);
names=["noPlot","explicitTimes","realTime"];
empty=struct('Name',"",'WallSeconds',zeros(1,options.repeats), ...
    'SetupSeconds',zeros(1,options.repeats),'FinalFlushSeconds',zeros(1,options.repeats), ...
    'VisualizationSeconds',zeros(1,options.repeats),'VisualizationWallFraction',zeros(1,options.repeats), ...
    'RenderedFrames',zeros(1,options.repeats),'FrameCountAvailable',true(1,options.repeats), ...
    'SurfaceCreations',zeros(1,options.repeats),'SurfaceValueUpdates',zeros(1,options.repeats), ...
    'AcceptedSteps',zeros(1,options.repeats),'AcceptedTime',zeros(1,options.repeats), ...
    'RunReports',{{}},'Coefficients',{{}});
cases=repmat(empty,1,numel(names));reference=[];
for index=1:numel(names),cases(index).Name=names(index);end
for repeat=1:options.repeats
    for index=1:numel(names)
        mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1],[options.resolution,options.resolution]);
        element=mdemat.common.fem.orthotopeExpansion(2,1,representation="nodal");
        space=mdemat.common.fem.Space(mesh,element);
        config=struct('advection',[1,.5],'ic',@(x)1+.1*sin(2*pi*x(1,:)).*cos(2*pi*x(2,:)), ...
            'dt',dt,'cfl',[],'tFinal',final,'tOdeIntName','fe','verbose',0);
        scheme=mdemat.application.hyperbolic.UwdgScheme(config=config);
        scheme.setObservation('runtime',struct('Level',0,'MemoryEnabled',false));
        panel=struct('Mode','2d','Field','U','ComponentId',1,'DatasetIds',"NUMERIC");
        layout=struct('Name','field','Size',[1,1],'Panels',panel);
        if names(index)=="noPlot",layout=struct([]);end
        session=mdemat.utils.visual.Visualizer(layout,visible=options.visible);
        cleanup=onCleanup(@()session.finalize(force=true));
        scheme.setObserver('visualizer',session);
        modes={'2d'};requested=[];
        if names(index)=="noPlot",modes={};end
        if names(index)=="explicitTimes",requested=times;end
        scheme.setObservation('plot',struct('PointsPerDimension',3,'Components',struct('U',1), ...
            'DatasetTypes',struct('NUMERIC','numeric'),'Modes',{modes},'Times',requested));
        rendered=0;created=0;updates=0;available=true;listeners={};
        % Scope defaults to this session's owned axes, not GROOT or a custom
        % RenderFn. Native real-time scheduling therefore stays unchanged.
        clock=tic;session.initialize();setup=toc(clock);
        if names(index)~="noPlot"
            target=session.Axes.field{1};
            set(target,'DefaultSurfaceCreateFcn',@watchSurface,'DefaultPatchCreateFcn',@watchSurface);
        end
        clock=tic;[state,run]=scheme.run(mdemat.custom.execution.SpatialState(space));
        flushClock=tic;drawnow;flush=toc(flushClock);wall=toc(clock)+setup;
        coefficients=state.Dofs.U;
        if isempty(reference),reference=coefficients;end
        assert(isequal(coefficients,reference),'mdemat:benchmark:ObservationNumerics', ...
            'Observation modes must produce bitwise identical coefficients.');
        assert(scheme.TDisc.Time.Now==final&&scheme.TDisc.Time.Count-1==options.steps, ...
            'mdemat:benchmark:ObservationClock','Observation must not alter accepted endpoints or step counts.');
        records=run.KernelTimers.Records;visualization=0;
        for record=1:numel(records)
            if string(records(record).Name)=="Visualization"
                visualization=records(record).Duration;break
            end
        end
        if names(index)~="noPlot"
            assert(visualization>0,'mdemat:benchmark:VisualizationTimer', ...
                'A plotted run must retain its measured positive Visualization timer.');
            assert(~available||rendered>0,'mdemat:benchmark:VisualizationFrames', ...
                'The native surface/patch observer must count actual complete frames.');
        end
        cases(index).WallSeconds(repeat)=wall;
        cases(index).SetupSeconds(repeat)=setup;
        cases(index).FinalFlushSeconds(repeat)=flush;
        cases(index).VisualizationSeconds(repeat)=visualization;
        cases(index).VisualizationWallFraction(repeat)=visualization/wall;
        if ~available,rendered=NaN;end
        cases(index).RenderedFrames(repeat)=rendered;
        cases(index).FrameCountAvailable(repeat)=available;
        cases(index).SurfaceCreations(repeat)=created;
        cases(index).SurfaceValueUpdates(repeat)=updates;
        cases(index).AcceptedSteps(repeat)=scheme.TDisc.Time.Count-1;
        cases(index).AcceptedTime(repeat)=scheme.TDisc.Time.Now;
        cases(index).RunReports{repeat}=run;
        cases(index).Coefficients{repeat}=coefficients;
        clear cleanup
        listeners={};
    end
end
report=struct('Schema','MdeMat.realtimeSimulationBenchmark','Release',version('-release'), ...
    'Resolution',options.resolution,'Degree',1,'StepSize',dt,'Steps',options.steps, ...
    'FinalTime',final,'ExplicitTimes',times,'Repeats',options.repeats,'Visible',options.visible, ...
    'Cases',cases,'OraclesPassed',true, ...
    'Scope','WallSeconds includes owned axes setup, scheme.run and a blocking final drawnow. Kernel Visualization includes the actual controller sampling/rendering phase; window pre-setup is separate. RenderedFrames uses owned surface/patch creation and value listeners, never a custom RenderFn. Real-time default frame policies can differ; explicitTimes requests the same five frames. Closed-cell coverage changes display geometry and is separately qualified in paired-source comparisons. No whole-PDE or same-frame speedup is inferred from dropped real-time frames.');

    function watchSurface(source,~)
        rendered=rendered+1;
        created=created+1;
        try
            property='CData';
            if isprop(source,'FaceVertexCData'),property='FaceVertexCData';end
            listeners{end+1}=addlistener(source,property,'PostSet',@updated); %#ok<AGROW>
        catch
            available=false;
        end
    end
    function updated(~,~)
        rendered=rendered+1;
        updates=updates+1;
    end
end
