function result=affineDiffusionExample(options)
%AFFINEDIFFUSIONEXAMPLE Manufactured physical PDE example with selectable mesh.
%   R=affineDiffusionExample(meshType="unstructured") solves one manufactured field
%   with actual continuous and LDG methods. The table reports physical errors,
%   not coefficient norms. plot=true gives each method its own figure with the
%   actual mesh; only an explicit outputDirectory writes accuracy tables.
%   method="h1" or "ldg" selects one method; "all" compares both.
%   finalTime, dt and an actual ODE integrator control the temporal solve.
%   This affine patch is an exactness check, not a temporal-order test.
arguments
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.resolution (1,1) double {mustBeInteger,mustBePositive}
    options.method (1,1) string {mustBeMember(options.method,["all","h1","ldg"])}
    options.degree (1,1) double {mustBeInteger,mustBePositive}
    options.finalTime (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.dt double {mustBeScalarOrEmpty,mustBeReal,mustBeFinite,mustBePositive}
    options.integrator
    options.plot (1,1) logical
    options.outputDirectory (1,1) string
    options.overwrite (1,1) logical
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.plotTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.plotInterval double {mustBeReal,mustBeFinite,mustBePositive,mustBeScalarOrEmpty}
    options.configFile (1,1) string
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
plotSchedule=mdemat.application.experiment.observationPlan(options);
callerPath=path;examplePath=onCleanup(@()path(callerPath));
addpath(fileparts(fileparts(mfilename('fullpath'))));
% A built-in name selects a real ordinary method; custom objects keep the original API.
if ~isempty(options.integrator)&&(isstring(options.integrator)||ischar(options.integrator))
    options.integrator=mdemat.common.ode.createIntegrator(string(options.integrator));
end

mesh=mdemat.common.geometry.boxMesh([0,1,0,1],repmat(options.resolution,1,2),type=options.meshType,seed=options.meshSeed);
cellType="quadrilateral";if options.meshType=="unstructured",cellType="triangle";end
T=options.finalTime;dt=options.dt;
if isempty(dt),dt=T/4;else,validateattributes(dt,{'double'},{'real','finite','scalar','positive'});end
exact=@(X,t)1+X(1,:)+X(2,:)+t;
referenceSource=mdematstudy.referenceSource(exact,fields="U");
problem=mdemat.application.parabolic.reactionDiffusionProblem([2,.25;.25,1],@(X)exact(X,0), ...
    density=2,reaction=3,sourceTime=@(t,X)2+3*exact(X,t), ...
    dirichletTime=@(t,X)exact(X,t),dirichletTimeDerivative=@(~,X)ones(1,size(X,2)));
names=["H1";"LDG"];
if options.method~="all",names=upper(options.method);end
count=numel(names);errors=zeros(count,3);dofs=zeros(count,1);solutions=struct();reports=struct();spaces=struct();
layouts=repmat(struct('Name',"",'Size',[1,1],'Panels',struct()),1,count);data=struct();
for k=1:count
    conformity="H1";if names(k)=="LDG",conformity="L2";end
    space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement(cellType,options.degree,conformity=conformity));
    live=[];observer=[];
    if options.plot
        displayPlan=mdemat.common.fem.interiorSamplingPlan(space,mdemat.utils.visual.samplingResolution(options.degree),closedCells=true);
        graph=mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
        meshView=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
        live=mdematstudy.LiveField(true,@(value)acceptedSamples(space,displayPlan,meshView,value),names(k),2,T,plotTimes=plotSchedule.RequestedTimes,reference=exact);
        observer=@(event,value)live.update(event,value);
    end
    [solution,report]=mdemat.application.parabolic.solveReactionDiffusion(problem,space,T, ...
        dt=dt,integrator=options.integrator,observer=observer);
    if solution.Time~=T
        error('mdemat:example:IncompleteRun','The accuracy example requires integration through finalTime.');
    end
    name=char(names(k));solutions.(name)=solution;reports.(name)=report;spaces.(name)=space;
    plan=mdemat.common.fem.samplingPlan(space,max(4,options.degree+2));
    values=mdemat.common.fem.sampleField(space,solution.U,plan,valueLayout="fieldsFirst");
    assessment=mdemat.utils.analyze.weightedError(values,exact(plan.Coordinates,T),plan.Weights);
    errors(k,:)=[assessment.L1,assessment.L2,assessment.LInf];dofs(k)=space.NGlobalDofs;
    if options.plot
        display=mdemat.common.fem.interiorSamplingPlan(space,mdemat.utils.visual.samplingResolution(options.degree),closedCells=true);
        sampled=mdemat.common.fem.sampleField(space,solution.U,display,valueLayout="fieldsFirst");
        view=mdemat.data.sample.fieldSamples(sampled,coordinates=display.Coordinates,connectivity=display.Connectivity);
        graph=mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
        view.Mesh=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
        data.(name)=struct('Type','numeric','Data',struct('U',view));
        panel=struct('Mode','2d','Field','U','ComponentId',1,'DatasetIds',names(k));
        layouts(k)=struct('Name',names(k),'Size',[1,1],'Panels',panel);
        live.close();
    end
end
accuracy=table(names,dofs,errors(:,1),errors(:,2),errors(:,3), ...
    'VariableNames',{'Method','Dofs','L1','L2','LInf'});
accuracy.Properties.UserData=struct('Equation','rho*u_t-div(K*grad(u))+c*u=s', ...
    'Field','u','ComponentIds',1,'Time',T,'MeshType',options.meshType, ...
    'SpatialNorm','physical positive quadrature','Reference','1+x+y+t', ...
    'Scope','Affine manufactured-solution check, not a mesh-convergence study');
result=struct('Version','1.0.0','Mesh',mesh,'Spaces',spaces,'Solutions',solutions,'Reports',reports, ...
    'Tables',struct('Accuracy',accuracy),'Manifest',struct(),'Visualization',[]);
if options.plot
    result.Visualization=mdemat.utils.visual.Visualizer(layouts);result.Visualization.render(data,time=T);
end
if strlength(options.outputDirectory)>0
    result.Manifest=mdemat.utils.io.writeTables(options.outputDirectory,result.Tables,prefix="general_diffusion", ...
        metadata=struct('Version','1.0.0','Study','affineDiffusionExample','MeshType',options.meshType), ...
        createDirectory=true,overwrite=options.overwrite);
end
result=mdemat.common.execution.exampleResult("parabolic","accuracy",options.meshType, ...
    solution=result.Solutions,tables=result.Tables,report=result.Reports,manifest=result.Manifest, ...
    visualization=result.Visualization,details=result);
result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
result.Details.Options=optionInfo;

end

function samples=acceptedSamples(space,plan,mesh,value)
values=mdemat.common.fem.sampleField(space,value.U,plan,valueLayout="fieldsFirst");
samples=mdemat.data.sample.fieldSamples(values,coordinates=plan.Coordinates,connectivity=plan.Connectivity);
samples.Mesh=mesh;
end
