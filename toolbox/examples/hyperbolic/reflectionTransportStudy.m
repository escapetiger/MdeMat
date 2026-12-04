function result=reflectionTransportStudy(options)
%REFLECTIONTRANSPORTSTUDY Closed specular transport on a Cartesian box.
%   R=reflectionTransportStudy(method="sldg",meshGrading=1.5) assesses all
%   reflected velocity components, rather than just their summed density.
%   Positive/zero speed(a) generates the distinct coordinate-sign orbit.
%   Each velocity has weight 1/nVelocity. Reflection exchanges components;
%   individual component masses need not be conserved.
%
%   experiment="space" refines the original Grid by interval bisection.
%   Automatic SL-DG uses one backward-Euler characteristic transfer, with no
%   ODE truncation error. Automatic upwind DG uses RK4 and one fixed step
%   chosen from the finest grid's resolution scale. Explicit dt/integrator
%   values are retained; step-halving differences are recorded separately.
%   experiment="benchmark" runs one reflected propagation problem. plot=true
%   shows density and a representative direction in independent Figures.
%   Files require outputDirectory; defaults create neither figures nor files.
arguments
    options.experiment (1,1) string {mustBeMember(options.experiment,["space","benchmark"])}
    options.method (1,1) string {mustBeMember(options.method,["sldg","uwdg"])}
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.meshGrading (1,:) double {mustBeReal,mustBeFinite,mustBePositive,mustBeNonempty}
    options.dimension (1,1) double {mustBeMember(options.dimension,1:3)}
    options.resolution (1,:) double {mustBeInteger,mustBePositive,mustBeFinite,mustBeNonempty}
    options.degree (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.levels (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.levels,2),mustBeFinite}
    options.finalTime (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.dt double {mustBeScalarOrEmpty,mustBeReal,mustBeFinite,mustBePositive}
    options.integrator (1,1) string {mustBeMember(options.integrator,["auto","be","bdf2","bdf3","sdirk2","sdirk3","exrk4","ssprk3"])}
    options.speed (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative,mustBeNonempty}
    options.phase (1,:) double {mustBeReal,mustBeFinite,mustBeNonempty}
    options.amplitude (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative,mustBeLessThan(options.amplitude,1)}
    options.frameRate (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.plot (1,1) logical
    options.outputDirectory (1,1) string
    options.overwrite (1,1) logical
    options.plotTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.plotInterval double {mustBeReal,mustBeFinite,mustBePositive,mustBeScalarOrEmpty}
    options.configFile (1,1) string
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
plotSchedule=mdemat.application.experiment.observationPlan(options);
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU> Scoped shared example helpers.
addpath(fileparts(fileparts(mfilename('fullpath'))));
% All scientific controls are explicit arguments; no hidden model patching.
if options.meshType~="structured"
    error('mdemat:example:ReflectionMesh','This reflected-characteristic study requires a Cartesian Grid.');
end
d=options.dimension;resolution=axisValues(options.resolution,d,'resolution');
grading=axisValues(options.meshGrading,d,'meshGrading');
speed=axisValues(options.speed,d,'speed');phase=axisValues(options.phase,d,'phase');
active=find(speed>0);nv=2^numel(active);signs=ones(d,nv);
for k=1:numel(active),signs(active(k),:)=1-2*bitget(0:nv-1,k);end
velocities=signs.*speed(:);velocityWeights=ones(nv,1)/nv;
initial=@(X)exactField(X,0,signs,speed,phase,options.amplitude);
referenceSource=mdematstudy.referenceSource(@(X,t)exactField(X,t,signs,speed,phase,options.amplitude),fields="U");
problem=mdemat.application.hyperbolic.specularTransportProblem(velocities,initial,weights=velocityWeights);
method=options.integrator;
if method=="auto"
    method="be";if options.method=="uwdg",method="exrk4";end
end
baseMesh=mdemat.common.geometry.boxMesh(repmat([0,1],1,d),resolution,grading=grading);
element=mdemat.common.fem.orthotopeExpansion(d,options.degree);
count=1;if options.experiment=="space",count=options.levels;end
spaces=cell(1,count);spaces{1}=mdemat.common.fem.Space(baseMesh,element);
for level=2:count
    mesh=mdemat.common.geometry.refineMesh(baseMesh,level-1);
    spaces{level}=mdemat.common.fem.Space(mesh,element);
end
step=options.dt;automaticStep=isempty(step);
scale=mdemat.custom.dg.timeStepScale(spaces{end},options.degree,options.method,speed);
if automaticStep
    step=options.finalTime;
    if options.method=="uwdg"&&scale.Rate>0,step=min(step,.2/scale.Rate);end
end
cases=repmat(struct('Level',1,'H',0,'Dt',step),1,count);
for level=1:count
    cases(level).Level=level;cases(level).H=gridDiameter(spaces{level}.Mesh);
end
exactSingleTransfer=options.method=="sldg"&&method=="be"&&step>=options.finalTime;
metadata=struct('Equation','f_t+v_j dot grad f_j=0; f_in(x,v)=f_out(x,R_n v)', ...
    'Boundary','specular','Bounds',repmat([0,1],1,d),'Velocities',velocities, ...
    'VelocityWeights',velocityWeights,'Speed',speed,'Phase',phase,'Amplitude',options.amplitude, ...
    'MeshGrading',grading,'Degree',options.degree,'Method',options.method,'Integrator',method, ...
    'Norm','All velocity components: weighted physical L1/L2; LInf is maximum component/point error', ...
    'TimeStepPolicy',struct('Automatic',automaticStep,'RequestedDt',options.dt, ...
    'UsedDt',step,'FinestResolutionScale',scale,'ExactSingleTransfer',exactSingleTransfer));
lastSpace=[];lastSolution=struct();lastReport=struct();diagnostics=cell(1,count);
componentErrors=[];actualSolves=0;viewer=[];plotPlan=[];meshView=[];
lastFrame=-Inf;lastPlotTime=[];lastFrameFlushed=false;plotClock=tic;
visualizationGuard=[];nextPlotNode=1;
try
    if options.experiment=="space"
        study=mdemat.common.execution.accuracyStudy(cases,@assess,mode="space");
        tables=study.Tables;report=study.Report;report.ActualSolves=actualSolves;
        report.TimeControlInterpretation='Step-halving sensitivity includes time discretization and repeated characteristic projections';
        if exactSingleTransfer
            report.TimeControlInterpretation='One exact characteristic interval with backward Euler; no ODE truncation error';
        end
        tables.Accuracy.Properties.UserData.Mathematics=metadata;
        tables.Diagnostics=vertcat(diagnostics{:});
    else
        [values,solution,inner,diagnostic,components]=runCase(spaces{1},step,true);
        lastSpace=spaces{1};lastSolution=solution;lastReport=inner;componentErrors=components;
        diagnostics{1}=diagnostic;actualSolves=1;
        Component=(1:nv).';Weight=velocityWeights;
        L1=components.ComponentL1;L2=components.ComponentL2;LInf=components.ComponentLInf;
        tables=struct('Accuracy',table(Component,Weight,L1,L2,LInf), ...
            'Diagnostics',diagnostic);
        tables.Accuracy.Properties.UserData=struct('Mathematics',metadata, ...
            'Interpretation','Single-resolution component errors, not a convergence-rate certificate');
        report=struct('Status','COMPLETED','ScientificStatus','PHYSICAL_ERROR_MEASURED', ...
            'ActualSolves',1,'Time',inner.Time,'AggregateErrors',values);
    end
catch failure
    % A stopped run retains its last accepted view under the existing
    % execution owner. Other failures release only this example's figures.
    if mdemat.common.execution.isStopped(failure)&&~isempty(visualizationGuard)
        visualizationGuard.cancel();
    end
    rethrow(failure);
end
tables.Velocity=table((1:nv).',velocityWeights,'VariableNames',{'Direction','Weight'});
for axis=1:d,tables.Velocity.("V"+axis)=velocities(axis,:).';end
for name=string(fieldnames(tables)).'
    info=tables.(name).Properties.UserData;
    if isempty(info),info=struct();end
    info.Mathematics=metadata;tables.(name).Properties.UserData=info;
end
tables.Diagnostics.Properties.UserData.Interpretation= ...
    'Mass sums every velocity with its weight; individual velocity masses can change by wall exchange. L2 is a physical weighted norm.';
tables.Diagnostics.Properties.UserData.ElapsedSecondsScope= ...
    ['solveAdvection wall time, including solver-owner construction, spatial assembly, time integration and optional accepted-state plots; ' ...
    'excludes mesh/element/time-method preparation, independent initial/final sampling and error assessment, and export.'];
manifest=struct();
if strlength(options.outputDirectory)>0
    manifest=mdemat.utils.io.writeTables(options.outputDirectory,tables, ...
        prefix="reflection_"+options.experiment,createDirectory=true,overwrite=options.overwrite, ...
        metadata=struct('ToolboxVersion','1.0.0','Experiment',options.experiment,'Mathematics',metadata));
end
if options.plot&&options.experiment=="space"
    figure=mdemat.utils.visual.createFigure(name="镜面反射输运 · 空间精度");
    visualizationGuard=armVisualization(figure);
    try
        ax=axes('Parent',figure);tab=tables.Accuracy;
        mdemat.utils.visual.plotConvergence(ax,tab.H,tab.L2,label="weighted phase-space L2");
        xlabel(ax,'maximum cell diameter');viewer=figure;
    catch failure
        delete(figure);rethrow(failure);
    end
end
% Space is an explicit field on the saved solution for existing GUI views.
lastSolution.Space=lastSpace;
state=struct('Space',lastSpace,'U',lastSolution.U,'Time',lastSolution.Time,'Method',options.method);
details=struct('Space',lastSpace,'Solver',struct('Method',options.method,'Integrator',string(className(method))), ...
    'Velocities',velocities,'VelocityWeights',velocityWeights,'Signs',signs, ...
    'MeshSelection',struct('Type',options.meshType,'Dimension',d,'Grading',grading, ...
    'Resolution',lastSpace.Mesh.Resolution),'Mathematics',metadata,'LastRun',lastReport, ...
    'ComponentErrors',componentErrors);
result=mdemat.common.execution.exampleResult("hyperbolic",options.experiment,options.meshType, ...
    state=state,solution=lastSolution,tables=tables,report=report,manifest=manifest, ...
    visualization=viewer,details=details);
result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
result.Details.Options=optionInfo;
if ~isempty(visualizationGuard),visualizationGuard.cancel();end

    function [record,inner]=assess(item,index)
        space=spaces{index};
        [record,solution,inner,diagnostic,components]=runCase(space,item.Dt,false);
        if exactSingleTransfer
            record.ControlL1=0;record.ControlL2=0;record.ControlLInf=0;
        else
            [~,control]=runCase(space,item.Dt/2,false);
            plan=mdemat.common.fem.samplingPlan(space,max(6,options.degree+3));
            primary=mdemat.common.fem.sampleField(space,solution.U,plan,valueLayout="fieldsFirst");
            refined=mdemat.common.fem.sampleField(space,control.U,plan,valueLayout="fieldsFirst");
            difference=aggregateError(primary,refined,plan.Weights,velocityWeights);
            record.ControlL1=difference.L1;record.ControlL2=difference.L2;record.ControlLInf=difference.LInf;
        end
        diagnostic.Level=index;diagnostics{index}=diagnostic;
        lastSpace=space;lastSolution=solution;lastReport=inner;componentErrors=components;
    end

    function [record,solution,inner,diagnostic,components]=runCase(space,dt,draw)
        actualSolves=actualSolves+1;
        plan=mdemat.common.fem.samplingPlan(space,max(6,options.degree+3));
        initialCoefficients=mdemat.common.fem.projectField(space,initial);
        initialSamples=mdemat.common.fem.sampleField(space,initialCoefficients,plan,valueLayout="fieldsFirst");
        integrator=mdemat.common.dae.structured.createIntegrator(method,options.finalTime);
        observer=[];
        if draw&&options.plot
            plotPlan=mdemat.common.fem.interiorSamplingPlan(space,mdemat.utils.visual.samplingResolution(options.degree),closedCells=true);
            graph=space.Mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
            meshView=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
            modes=["1d","2d","points"];
            panel=struct('Mode',modes(d),'Field','U','ComponentId',1,'DatasetIds',"NUMERIC");
            layouts=repmat(struct('Name',"",'Size',[1,1],'Panels',panel),1,2);
            layouts(1).Name="reflection_density";layouts(2).Name="reflection_direction";
            layouts(2).Panels.ComponentId=2;
            viewer=mdemat.utils.visual.Visualizer(layouts);observer=@observe;
            visualizationGuard=armVisualization(viewer);
            control=mdemat.common.execution.currentControl();
            if ~isempty(control),control.addVisualization('reflection',viewer);end
        end
        started=tic;
        [solution,inner]=mdemat.application.hyperbolic.solveAdvection(problem,space,integrator, ...
            dt=dt,method=options.method,observer=observer);
        elapsed=toc(started);
        samples=mdemat.common.fem.sampleField(space,solution.U,plan,valueLayout="fieldsFirst");
        exact=exactField(plan.Coordinates,solution.Time,signs,speed,phase,options.amplitude);
        [norms,components]=aggregateError(samples,exact,plan.Weights,velocityWeights);
        weights=space.integrationWeights();initialMass=(weights.'*initialCoefficients)*velocityWeights;
        finalMass=(weights.'*solution.U)*velocityWeights;
        initialL2=weightedL2(initialSamples,plan.Weights,velocityWeights);
        finalL2=weightedL2(samples,plan.Weights,velocityWeights);
        record=struct('H',gridDiameter(space.Mesh),'Dt',dt,'Dofs',space.NGlobalDofs*nv, ...
            'Time',solution.Time,'L1',norms.L1,'L2',norms.L2,'LInf',norms.LInf);
        Level=1;Time=solution.Time;H=record.H;RequestedDt=dt;Steps=inner.Time.Steps;
        InitialMass=initialMass;FinalMass=finalMass;MassChange=finalMass-initialMass;
        InitialL2=initialL2;FinalL2=finalL2;ElapsedSeconds=elapsed;
        diagnostic=table(Level,Time,H,RequestedDt,Steps,InitialMass,FinalMass,MassChange, ...
            InitialL2,FinalL2,ElapsedSeconds);
    end

    function observe(event,value)
        if isempty(value)||~isstruct(value)||~isfield(value,'U'),return;end
        control=mdemat.common.execution.currentControl();
        force=strcmp(event.Kind,'terminated')||value.Time>=options.finalTime|| ...
            ~isempty(control)&&control.StopRequested;
        if ~isempty(lastPlotTime)&&value.Time==lastPlotTime
            % The last accepted state may have used limitrate. Paint it at
            % termination without resampling or updating the same artists.
            if force&&~lastFrameFlushed,drawnow;lastFrameFlushed=true;end
            return
        end
        if ~isempty(plotSchedule.RequestedTimes)
            nodeDue=false;tolerance=32*eps(abs(value.Time));
            while nextPlotNode<=numel(plotSchedule.RequestedTimes)&&plotSchedule.RequestedTimes(nextPlotNode)<=value.Time+tolerance
                nodeDue=true;nextPlotNode=nextPlotNode+1;
            end
            if ~force&&~nodeDue,return;end
            force=force||nodeDue;
        elseif ~force&&toc(plotClock)-lastFrame<1/options.frameRate
            return
        end
        coefficients=[value.U*velocityWeights,value.U(:,1)];
        sampled=mdemat.common.fem.sampleField(value.Space,coefficients,plotPlan,valueLayout="fieldsFirst");
        args={'coordinates',plotPlan.Coordinates};
        if isfield(plotPlan,'Connectivity'),args=[args,{'connectivity',plotPlan.Connectivity}];end
        view=mdemat.data.sample.fieldSamples(sampled,args{:});view.Mesh=meshView;
        drawMode="limitrate";if force,drawMode="flush";end
        viewer.render(struct('NUMERIC',struct('Type','numeric','Data',struct('U',view))), ...
            time=value.Time,title="镜面反射 · 密度与代表方向",drawMode=drawMode);
        lastFrame=toc(plotClock);lastPlotTime=value.Time;lastFrameFlushed=force;
    end

end

function guard=armVisualization(candidate)
% Capture the owned resource by value, independently of the mutable nested
% workspace. Cancellation transfers it to the returned result/partial owner.
guard=onCleanup(@()releaseVisualization(candidate));
end
function releaseVisualization(candidate)
if isa(candidate,'mdemat.utils.visual.Visualizer')&&isvalid(candidate)
    candidate.finalize(force=true);
elseif isgraphics(candidate,'figure')
    delete(candidate);
end
end
function value=axisValues(value,d,name)
if ~(isscalar(value)||numel(value)==d)
    error('mdemat:example:ReflectionAxisShape','%s requires one scalar or one entry per coordinate.',name);
end
value=reshape(value,1,[]);if isscalar(value),value=repmat(value,1,d);end
end
function h=gridDiameter(mesh)
widths=mesh.Spacings;h=sqrt(sum(cellfun(@max,widths).^2));
end
function values=exactField(X,t,signs,speed,phase,amplitude)
values=ones(size(signs,2),size(X,2));
for axis=1:size(X,1)
    values=values.*cos(pi*(signs(axis,:).'*X(axis,:)-speed(axis)*t)+phase(axis));
end
values=1+amplitude*values;
end
function [norms,components]=aggregateError(values,reference,weights,velocityWeights)
components=mdemat.utils.analyze.weightedError(values,reference,weights);
norms=struct('L1',velocityWeights.'*components.ComponentL1, ...
    'L2',norm(sqrt(velocityWeights).*components.ComponentL2), ...
    'LInf',max(components.ComponentLInf));
end
function value=weightedL2(samples,weights,velocityWeights)
norms=mdemat.utils.analyze.weightedError(samples,zeros(size(samples)),weights);
value=norm(sqrt(velocityWeights).*norms.ComponentL2);
end
function name=className(method)
catalog=mdemat.common.dae.structured.methodCatalog();
selected=find(strcmpi(method,[catalog.Name]),1);
name="mdemat.common.dae.structured."+catalog(selected).ClassName;
end
