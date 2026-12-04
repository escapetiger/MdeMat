function result=runConservationCase(options,equation,optionInfo)
%RUNCONSERVATIONCASE Shared numerical execution for two fixed physical models.
% Public entries resolve and validate their own options exactly once. This
% private helper preserves the common DG solve, references and export path;
% it is not an additional configurable public conservation-law experiment.
arguments
    options (1,1) struct
    equation (1,1) string {mustBeMember(equation,["burgers","linear-system"])}
    optionInfo (1,1) struct
end
plotSchedule=mdemat.application.experiment.observationPlan(options);
options.equation=equation;
if ~isfield(options,'shock'),options.shock=false;end
% A built-in name selects a real ordinary method; custom objects keep the original API.
if ~isempty(options.integrator)&&(isstring(options.integrator)||ischar(options.integrator))
    options.integrator=mdemat.common.ode.createIntegrator(string(options.integrator));
end

d=options.dimension;degree=options.degree;
if options.shock
    if d~=1||options.equation~="burgers"
        error('mdemat:example:ConservationShock','shock=true is the one-dimensional Burgers P0 specialization.');
    end
    degree=0;
end
periodic=~options.shock;
mesh=mdemat.common.geometry.boxMesh(repmat([0,1],1,d),repmat(options.resolution,1,d), ...
    type=options.meshType,periodic=periodic,seed=options.meshSeed);
if options.meshType=="structured",types=["interval","quadrilateral","hexahedron"];
else,types=["interval","triangle","tetrahedron"];end
space=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement(types(d),degree));
if options.equation=="burgers"
    velocity=[1;.3;-.2];velocity=velocity(1:d);
    flux=@(X,t,U)reshape(U.^2/2,1,1,[]).*reshape(velocity,1,d,1);
    waves=@(X,t,L,R,n)abs(velocity.'*n)*max(abs(L),abs(R));
    components=1;
    if options.shock
        if isa(mesh,'mdemat.data.mesh.Grid'),axis=mesh.Vertices{1};else,axis=sort(mesh.Vertices(:,1)).';end
        cut=axis(floor((numel(axis)+1)/2));
        initial=@(X)double(X(1,:)<cut);
        exact=@(X,t)double(X(1,:)<cut+t/2);
        problem=mdemat.application.hyperbolic.conservationLawProblem(flux,waves,initial, ...
            boundaryType="exterior",boundaryState=@(X,t,U,n)repmat(double(n(1)<0),1,size(X,2)));
    else
        if options.finalTime>=1/(.3*pi)
            error('mdemat:example:BurgersReference','This smooth characteristic reference is valid only before shock formation.');
        end
        initial=@(X).8+.15*sin(2*pi*X(1,:));
        exact=@(X,t)burgersReference(X(1,:),t);
        problem=mdemat.application.hyperbolic.conservationLawProblem(flux,waves,initial);
    end
else
    Q=[sqrt(3)/2,-.5;.5,sqrt(3)/2];velocities=[.7,.2,-.1;-.4,.3,.2];velocities=velocities(:,1:d);
    matrices=cell(1,d);
    for j=1:d,matrices{j}=Q*diag(velocities(:,j))*Q.';end
    initial=@(X)Q*[sin(2*pi*sum(X,1));.6*cos(2*pi*sum(X,1))];
    exact=@(X,t)Q*[sin(2*pi*(sum(X,1)-sum(velocities(1,:))*t)); ...
        .6*cos(2*pi*(sum(X,1)-sum(velocities(2,:))*t))];
    problem=mdemat.application.hyperbolic.conservationLawProblem( ...
        @(X,t,U)systemFlux(U,matrices), ...
        @(X,t,L,R,n)repmat(max(abs(velocities*n)),1,size(X,2)),initial,components=2);
    components=2;
end
referenceSource=mdematstudy.referenceSource(exact,fields="U");
integrator=options.integrator;
if isempty(integrator),integrator=mdemat.common.ode.Ssprk3Integrator();end
owner=mdemat.application.hyperbolic.ConservationLawSolver(space,integrator,maxBytes=options.maxBytes);
viewer=[];observer=[];displayPlan=[];meshView=[];lastTime=[];lastFrame=-Inf;plotClock=[];nextPlotNode=1;
if options.plot
    displayPlan=mdemat.common.fem.interiorSamplingPlan(space,mdemat.utils.visual.samplingResolution(degree),closedCells=true);
    graph=mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
    meshView=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
    if d==1,mode="1d";elseif d==2,mode="2d";else,mode="points";end
    layouts=repmat(struct('Name',"",'Size',[1,1],'Panels',struct()),1,components);
    for component=1:components
        panel=struct('Mode',mode,'Field','U','ComponentId',component,'DatasetIds',"NUMERIC");
        layouts(component)=struct('Name',"component_"+component,'Size',[1,1],'Panels',panel);
    end
    viewer=mdemat.utils.visual.Visualizer(layouts);plotClock=tic;observer=@observe;
    control=mdemat.common.execution.currentControl();
    if ~isempty(control),control.addVisualization('conservation',viewer);end
end
try
    % Keep the persisted model identifier stable for existing continuations.
    % This identity is data; the removed public configurator is not invoked.
    [solution,report,continuation]=owner.solve(problem,[0,options.finalTime], ...
        dt=options.dt,cfl=options.cfl,history=true,observer=observer,runtime=options.runtime, ...
        modelIdentity=struct('Example','conservationLawExample','Equation',options.equation,'Dimension',d,'Shock',options.shock));
catch failure
    if ~isempty(viewer)&&~mdemat.common.execution.isStopped(failure),viewer.finalize(force=true);end
    rethrow(failure);
end
plan=mdemat.common.fem.samplingPlan(space,max(6,degree+3));
sampled=mdemat.common.fem.sampleField(space,solution.U,plan,valueLayout="fieldsFirst");
assessment=mdemat.utils.analyze.weightedError(sampled,exact(plan.Coordinates,solution.Time),plan.Weights);
Component=(1:components).';Scale=repmat(mesh.computeMeasure(),components,1);
L1=assessment.ComponentL1;L2=assessment.ComponentL2;LInf=assessment.ComponentLInf;
Time=repmat(solution.Time,components,1);Degree=repmat(degree,components,1);
accuracy=table(Component,Time,Degree,Scale,L1,L2,LInf);
accuracy.Properties.UserData=struct('Equation',char(options.equation), ...
    'SpatialNorm','physical positive quadrature','Reference','physical solution at accepted time', ...
    'Scope','One-resolution physical-error check; not a convergence-rate certificate');
manifest=struct();
tables=struct('Accuracy',accuracy);
if strlength(options.outputDirectory)>0
    directory=options.outputDirectory;
    manifest=mdemat.utils.io.writeTables(directory,tables,prefix=options.equation+"_"+options.meshType, ...
        createDirectory=true,overwrite=options.overwrite, ...
        metadata=struct('ToolboxVersion','1.0.0','Equation',options.equation,'MeshType',options.meshType, ...
        'Dimension',d,'Degree',degree,'Comparison','Exact physical solution at the accepted endpoint'));
end
result=struct('Version','1.0.0','Equation',options.equation,'MeshType',options.meshType, ...
    'Mesh',mesh,'Space',space,'Problem',problem,'Solver',owner,'Solution',solution, ...
    'Report',report,'Continuation',continuation,'Assessment',assessment,'Tables',tables, ...
    'Visualization',viewer,'Manifest',manifest);

result=mdemat.common.execution.exampleResult("hyperbolic","benchmark",options.meshType, ...
    state=owner,solution=result.Solution,tables=result.Tables,report=result.Report, ...
    manifest=result.Manifest,visualization=result.Visualization,details=result);
result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
result.Details.Options=optionInfo;

    function observe(event,~)
        if ~event.StateAvailable||(~isempty(lastTime)&&event.Time==lastTime),return;end
        nodeDue=false;
        if ~isempty(plotSchedule.RequestedTimes)
            tolerance=32*eps(abs(event.Time));
            while nextPlotNode<=numel(plotSchedule.RequestedTimes)&&plotSchedule.RequestedTimes(nextPlotNode)<=event.Time+tolerance
                nodeDue=true;nextPlotNode=nextPlotNode+1;
            end
            if ~nodeDue&&~strcmp(event.Kind,'terminated'),return;end
        elseif strcmp(event.Kind,'accepted')&&toc(plotClock)-lastFrame<1/options.frameRate
            return
        end
        values=mdemat.common.fem.sampleField(space,owner.Integrator.State,displayPlan,valueLayout="fieldsFirst");
        args={'coordinates',displayPlan.Coordinates};
        if isfield(displayPlan,'Connectivity'),args=[args,{'connectivity',displayPlan.Connectivity}];end
        view=mdemat.data.sample.fieldSamples(values,args{:});view.Mesh=meshView;
        datasets.NUMERIC=struct('Type','numeric','Data',struct('U',view));
        drawMode="limitrate";
        if nodeDue||strcmp(event.Kind,'terminated'),drawMode="flush";end
        viewer.render(datasets,time=event.Time,title=options.equation,drawMode=drawMode);
        lastFrame=toc(plotClock);lastTime=event.Time;
    end
end
function F=systemFlux(U,matrices)
F=zeros(size(U,1),numel(matrices),size(U,2));
for j=1:numel(matrices),F(:,j,:)=reshape(matrices{j}*U,size(U,1),1,[]);end
end
function value=burgersReference(x,t)
% Before t*=1/(.3*pi), xi+.15*t*sin(2*pi*xi) is strictly increasing.
% Since u0 lies in [.65,.95], [x-.95*t,x-.65*t] brackets every foot.
% Bisection contracts this interval even close to t*, where unprotected
% Newton can diverge. Shift the mean advection before evaluating the root
% equation; unwrapped feet retain the periodic sine's physical phase.
shifted=x-.8*t;lower=x-.95*t;upper=x-.65*t;
for k=1:64
    feet=lower+(upper-lower)/2;
    if all(feet==lower|feet==upper,'all')
        break
    end
    residual=feet+.15*t*sin(2*pi*feet)-shifted;
    left=residual<=0;
    lower(left)=feet(left);upper(~left)=feet(~left);
end
feet=lower+(upper-lower)/2;
value=.8+.15*sin(2*pi*feet);
end
