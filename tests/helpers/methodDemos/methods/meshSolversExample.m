function result=meshSolversExample(options)
%MESHSOLVERSEXAMPLE Actual PDE methods on selectable structured/unstructured meshes.
%   R=meshSolversExample(meshType="unstructured") runs bounded two-dimensional
%   Poisson, diffusion and transport problems without figures or files.
%   plot=true draws the conforming Poisson field and its actual cell edges.
%   The named concrete algorithms below remain independently constructible.
%   See also mdemat.application.discretizeBox, mdemat.common.geometry.boxMesh.
arguments
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])} = "structured"
    options.resolution (1,1) double {mustBeInteger,mustBePositive} = 4
    options.plot (1,1) logical = false
    options.smoke (1,1) logical = false
    options.research (1,1) struct = struct()
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite} = 0
    options.outputDirectory (1,1) string = ""
    options.overwrite (1,1) logical = false
end
% Research patches only the explicitly declared numerical controls.
options=bindFixtureOptions(options,options,struct(),{'resolution','meshSeed'});
if options.smoke,options.plot=false;options.outputDirectory="";end

n=options.resolution;
mesh=mdemat.common.geometry.boxMesh([0,1,0,1],[n,n],type=options.meshType,seed=options.meshSeed);
if options.meshType=="structured",cellType="quadrilateral";else,cellType="triangle";end
dg=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement(cellType,2));
h1=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement(cellType,2));
u=@(X)1+X(1,:).^2+X(2,:).^2;
problem=mdemat.application.elliptic.poissonProblem(-4,boundaryType="dirichlet",boundaryValue=u);
ldg=mdemat.application.elliptic.LdgPoissonSolver(dg);[solutions.LDG,reports.LDG]=ldg.solve(problem);
pdg=mdemat.application.elliptic.PdgPoissonSolver(dg);[solutions.PDG,reports.PDG]=pdg.solve(problem);
cg=mdemat.application.elliptic.ConformingPoissonSolver(h1);
[solutions.CG,reports.CG]=cg.solve(-4,dirichlet=@(X)1+X(1,:,:).^2+X(2,:,:).^2);

% A structured simplicial lattice is the compatible structured alternative
% for CR; a quadrilateral is never silently given a triangular reference dual.
if options.meshType=="structured"
    simplices=mdemat.common.geometry.boxMesh([0,1,0,1],[n,n], ...
        type="unstructured",perturbation=0);
else
    simplices=mesh;
end
crSpace=mdemat.common.fem.Space(simplices,mdemat.common.fem.crouzeixRaviartElement("triangle"));
cr=mdemat.application.elliptic.NonconformingPoissonSolver(crSpace);
[solutions.CR,reports.CR]=cr.solve(-4,dirichlet=@(X)1+X(1,:,:).^2+X(2,:,:).^2);
flux=mdemat.common.fem.Space(mesh,mdemat.common.fem.raviartThomasElement(cellType,0));
pressure=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement(cellType,0));
mixed=mdemat.application.elliptic.MixedPoissonSolver(flux,pressure);
[solutions.Mixed,reports.Mixed]=mixed.solve(-4,pressure=@(X)1+X(1,:,:).^2+X(2,:,:).^2);
if options.meshType=="structured",plateElement=mdemat.common.fem.bognerFoxSchmitElement();
else,plateElement=mdemat.common.fem.morleyElement();end
plateSpace=mdemat.common.fem.Space(mesh,plateElement);
jet=struct('Value',@(X)1+X(1,:,:).^2+X(2,:,:).^2, ...
    'Gradient',@(X)2*X, ...
    'Hessian',@(X)repmat(2*eye(2),1,1,size(X,2)));
plate=mdemat.application.elliptic.BiharmonicSolver(plateSpace);
[solutions.Plate,reports.Plate]=plate.solve(0,value=jet);

% FD method selection is explicit: Cartesian differences on Grid, local
% polynomial generalized differences on the unstructured simplex vertices.
if options.meshType=="structured"
    differences=mdemat.common.fdm.LaplacianOperator(mesh);
    [x,y]=ndgrid(mesh.Vertices{:});points=[x(:),y(:)].';
else
    differences=mdemat.common.fdm.GeneralizedLaplacianOperator(mesh);
end
if options.meshType=="unstructured",points=differences.Plan.Points;end
nodal=u(points).';
boundaries=repmat(struct('Axis',1,'Side',"lower",'Alpha',1,'Beta',0,'Values',[]),1,4);
for d=1:2
    boundaries(2*d-1).Axis=d;boundaries(2*d).Axis=d;boundaries(2*d).Side="upper";
    boundaries(2*d-1).Values=u(points(:,points(d,:)==0)).';
    boundaries(2*d).Values=u(points(:,points(d,:)==1)).';
end
fd=mdemat.application.elliptic.FiniteDifferencePoissonSolver(mesh,operator=differences);
[solutions.FD,reports.FD]=fd.solve(-4*ones(size(nodal)),boundaries);
reaction=mdemat.application.elliptic.FiniteDifferenceReactionDiffusionSolver(mesh,operator=differences);
[solutions.Reaction,reports.Reaction]=reaction.solve(-4+nodal.^3,@(z)z.^3,@(z)3*z.^2,boundaries);
fdHeat=mdemat.application.parabolic.FiniteDifferenceHeatSolver(mesh,operator=differences);
[solutions.FDHeat,reports.FDHeat]=fdHeat.solve(nodal,.02,boundaries,forcing=-4*ones(size(nodal)),dt=.01);

heat=mdemat.application.parabolic.HeatSolver(h1);
initial=mdemat.common.fem.interpolateField(h1,@(X)1+X(1,:,:).^2+X(2,:,:).^2);
[solutions.Heat,reports.Heat]=heat.solve(initial,.02,dt=.01,source=-4, ...
    dirichlet=@(X)1+X(1,:,:).^2+X(2,:,:).^2);
diffusion=mdemat.application.parabolic.diffusionProblem(1,u, ...
    boundaryType="dirichlet",boundaryValue=@(X,t)u(X)+4*t);
ldgHeat=mdemat.application.parabolic.LdgDiffusionSolver(dg,mdemat.common.dae.structured.BeIntegrator(.02));
[solutions.LDGHeat,reports.LDGHeat]=ldgHeat.solve(diffusion,dt=.01);

initial=@(X)1+X(1,:)+2*X(2,:);
transport=mdemat.application.hyperbolic.advectionProblem([.5;.25],initial, ...
    boundaryType="dirichlet",boundaryValue=@(X,t)initial(X)-t);
upwind=mdemat.application.hyperbolic.UpwindAdvectionSolver(dg,mdemat.common.dae.structured.BeIntegrator(.02));
[solutions.Upwind,reports.Upwind]=upwind.solve(transport,dt=.01);
sl=mdemat.application.hyperbolic.SemiLagrangianAdvectionSolver(dg,mdemat.common.dae.structured.BeIntegrator(.02));
[solutions.SemiLagrangian,reports.SemiLagrangian]=sl.solve(transport,dt=.01);
spaces=struct('DG',dg,'H1',h1,'CR',crSpace,'Flux',flux,'Pressure',pressure,'Plate',plateSpace);
result=struct('Version','1.0.0','Tables',struct('Methods',table(string(fieldnames(solutions)),'VariableNames',{'Method'})),'Manifest',struct(),'Visualization',[],'MeshType',options.meshType,'Mesh',mesh,'CRMesh',simplices, ...
    'Spaces',spaces,'Solutions',solutions,'Reports',reports);
if options.plot
    plan=mdemat.common.fem.interiorSamplingPlan(h1,3);
    values=mdemat.common.fem.sampleField(h1,solutions.CG.U,plan,valueLayout="fieldsFirst");
    view=mdemat.data.sample.fieldSamples(values,coordinates=plan.Coordinates,connectivity=plan.Connectivity);
    graph=mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
    view.Mesh=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
    data.NUMERIC=struct('Type','numeric','Data',struct('U',view));
    panel=struct('Mode','2d','Field','U','ComponentId',1,'DatasetIds',"NUMERIC");
    layout=struct('Name','solution','Size',[1,1],'Panels',panel);
    result.Visualization=mdemat.utils.visual.Visualizer(layout);
    result.Visualization.render(data);
end
if strlength(options.outputDirectory)>0
    result.Manifest=mdemat.utils.io.writeTables(options.outputDirectory,result.Tables,prefix="mesh_solvers", ...
        metadata=struct('Version','1.0.0','MeshType',options.meshType),createDirectory=true,overwrite=options.overwrite);
end

result=mdemat.common.execution.exampleResult("methods","diagnostic",options.meshType, ...
    solution=result.Solutions,tables=result.Tables,report=result.Reports,manifest=result.Manifest, ...
    visualization=result.Visualization,details=result);

end

function config=bindFixtureOptions(config,public,defaults,keys)
% Development-only policy adapters are not installed numerical APIs.
callerPath=path;guard=onCleanup(@()path(callerPath)); %#ok<NASGU>
addpath(fullfile(fileparts(mdemat.utils.environment.toolboxRoot()),'tests','helpers','methodDemos'));
config=methodsupport.studyConfig(config,methodsupport.exampleOptions(public),defaults,keys);
end
