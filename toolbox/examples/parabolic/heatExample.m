function result=heatExample(options)
%HEATEXAMPLE One periodic heat mode with FDM, continuous FEM or LDG.
%   u_t=u_xx, u(x,0)=sin(x), x in [0,2*pi), with periodic traces.
%   The exact field is exp(-t)*sin(x) for every method and mesh. degree
%   applies to FEM; integrator selects an actual ordinary time method.
%   Error norms identify nodal sampling (FDM) or physical quadrature (FEM).
arguments
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.plot (1,1) logical
    options.outputDirectory (1,1) string
    options.overwrite (1,1) logical
    options.resolution (1,1) double {mustBeInteger,mustBeFinite,mustBePositive}
    options.finalTime (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.method (1,1) string {mustBeMember(options.method,["fdm","h1","ldg"])}
    options.degree double {mustBeScalarOrEmpty,mustBeInteger,mustBeFinite,mustBePositive}
    options.integrator (1,1) string {mustBeMember(options.integrator,["be","bdf2","bdf3","sdirk2","sdirk3","exrk4","ssprk3"])}
    options.plotTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.plotInterval double {mustBeReal,mustBeFinite,mustBePositive,mustBeScalarOrEmpty}
    options.configFile (1,1) string
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
plotSchedule=mdemat.application.experiment.observationPlan(options);
callerPath=path;examplePath=onCleanup(@()path(callerPath));
addpath(fileparts(fileparts(mfilename('fullpath'))));
if options.method=="fdm"&&~isempty(options.degree)
    error('mdemat:example:InapplicableDegree','degree is a finite-element parameter; omit it for method="fdm".');
end
definition=struct('Equation',"u_t=u_xx",'Domain',[0,2*pi], ...
    'Boundary',"Periodic",'Initial',"sin(x)",'Exact',"exp(-t)*sin(x)");
referenceSource=mdematstudy.referenceSource(@(X,t)exp(-t)*sin(X(1,:)));
if options.method~="fdm"
    if isempty(options.degree),options.degree=1;end
    mesh=mdemat.common.geometry.boxMesh(definition.Domain,options.resolution, ...
        type=options.meshType,seed=options.meshSeed,periodic=true);
    if options.method=="h1"
        element=mdemat.common.fem.lagrangeElement("interval",options.degree);
    else
        element=mdemat.common.fem.modalElement("interval",options.degree);
    end
    space=mdemat.common.fem.Space(mesh,element);
    problem=mdemat.application.parabolic.reactionDiffusionProblem(1,@(X)sin(X(1,:)),boundaryType="periodic");
    live=[];observer=[];
    if options.plot
        display=mdemat.common.fem.interiorSamplingPlan(space,mdemat.utils.visual.samplingResolution(options.degree),closedCells=true);
        graph=mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
        meshView=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
        live=mdematstudy.LiveField(true,@(value)finiteElementSamples(space,display,meshView,value),"heat",1,options.finalTime,plotTimes=plotSchedule.RequestedTimes,reference=@(X,t)exp(-t)*sin(X(1,:)));
        observer=@(event,value)live.update(event,value);
    end
    [solution,report]=mdemat.application.parabolic.solveReactionDiffusion(problem,space,options.finalTime, ...
        dt=options.dt,method=options.integrator,observer=observer);
    if ~isempty(live),live.close();end
    exact=@(X)exp(-solution.Time)*sin(X(1,:));
    result=mdematstudy.finishFemProblemExample("heat",space,solution,report,exact,options);
    result.Details.ProblemDefinition=definition;
    result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
    result.Details.Options=optionInfo;
    return;
end
[mesh,operator,points]=mdematstudy.fdmExampleMesh([0,2*pi],options.resolution, ...
    meshType=options.meshType,meshSeed=options.meshSeed,periodic=true);
x=points(1,:).';T=options.finalTime;
owner=mdemat.application.parabolic.FiniteDifferenceHeatSolver(mesh,operator=operator);
live=[];observer=[];
if options.plot
    graph=mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
    meshView=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
    live=mdematstudy.LiveField(true,@(value)acceptedSamples(mesh,operator,meshView,value),"heat",1,T,plotTimes=plotSchedule.RequestedTimes,reference=@(X,t)exp(-t)*sin(X(1,:)));
    observer=@(event,value)live.update(event,value);
end
[solution,report]=owner.solve(sin(x),T,periodic=true,dt=options.dt,method=options.integrator,observer=observer);
if ~isempty(live),live.close();end
exact=exp(-T)*sin(x);
result=mdematstudy.finishFdmExample("heat",owner,solution,report,exact,points,options);
result.Details.ProblemDefinition=definition;
result.Details.Discretization="fdm";
result.Details.Solver=struct('Method',"fdm",'Class',string(class(owner)),'Integrator',options.integrator);
result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
result.Details.Options=optionInfo;
end

function samples=finiteElementSamples(space,plan,mesh,value)
values=mdemat.common.fem.sampleField(space,value.U,plan,valueLayout="fieldsFirst");
samples=mdemat.data.sample.fieldSamples(values,coordinates=plan.Coordinates,connectivity=plan.Connectivity);
samples.Mesh=mesh;
end

function samples=acceptedSamples(mesh,operator,meshView,value)
values=value.Values;
if isa(mesh,'mdemat.data.mesh.Grid')
    if value.Periodic,values=[values;values(1,:)];end
    samples=mdemat.data.sample.fieldSamples(values.',axes=mesh.Vertices);
else
    values=values(operator.Plan.MeshVertexToNode,:);
    samples=mdemat.data.sample.fieldSamples(values.',coordinates=mesh.Vertices.',connectivity=mesh.Elements);
end
samples.Mesh=meshView;
end
