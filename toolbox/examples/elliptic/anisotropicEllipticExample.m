function result=anisotropicEllipticExample(options)
%ANISOTROPICELLIPTICEXAMPLE Manufactured physical PDE example with selectable mesh.
%   R=anisotropicEllipticExample(meshType="unstructured",dimension=2) solves a quadratic
%   manufactured field with variable anisotropic conductivity, drift, reaction
%   and mixed Dirichlet/Neumann/Robin data. Dimension may be 1, 2 or 3.
%   plot=true gives each method its own figure, including actual mesh edges.
%   method="all" compares both methods; "h1" or "ldg" selects one.
%   degree controls the spatial polynomial degree (default two).
%   Only an explicit outputDirectory exports physical error tables.
arguments
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.dimension (1,1) double {mustBeMember(options.dimension,1:3)}
    options.resolution (1,1) double {mustBeInteger,mustBePositive}
    options.method (1,1) string {mustBeMember(options.method,["all","h1","ldg"])}
    options.degree (1,1) double {mustBeInteger,mustBePositive}
    options.plot (1,1) logical
    options.outputDirectory (1,1) string
    options.overwrite (1,1) logical
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.configFile (1,1) string
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU> Scoped shared example helpers.
addpath(fileparts(fileparts(mfilename('fullpath'))));
d=options.dimension;
mesh=mdemat.common.geometry.boxMesh(repmat([0,1],1,d), ...
    repmat(options.resolution,1,d),type=options.meshType,seed=options.meshSeed);
if d==1
    cellType="interval";
elseif d==2&&options.meshType=="structured"
    cellType="quadrilateral";
elseif d==2
    cellType="triangle";
elseif options.meshType=="structured"
    cellType="hexahedron";
else
    cellType="tetrahedron";
end
% K_jj=2+x_j, b_j=j/10, c=1, u=1+sum_j x_j^2.
% Hence -div(K grad u)=-4*d-4*sum_j x_j.
exact=@(X)1+sum(X.^2,1);drift=(1:d).'/10;
referenceSource=mdematstudy.referenceSource(exact,fields="U");
force=@(X)-4*d-4*sum(X,1)+2*drift.'*X+exact(X);
names=["H1";"LDG"];
if options.method~="all",names=upper(options.method);end
count=numel(names);errors=zeros(count,3);dofs=zeros(count,1);
spaces=struct();solutions=struct();reports=struct();data=struct();
layouts=repmat(struct('Name',"",'Size',[1,1],'Panels',struct()),1,count);
for k=1:count
    if names(k)=="H1"
        element=mdemat.common.fem.lagrangeElement(cellType,options.degree);
    else
        element=mdemat.common.fem.modalElement(cellType,options.degree);
    end
    space=mdemat.common.fem.Space(mesh,element);
    [D,N,R]=boundarySets(space);
    problem=mdemat.application.elliptic.ellipticProblem(force,coefficient=@conductivity, ...
        reaction=1,drift=drift,boundaryType="mixed", ...
        dirichletFacets=D,dirichlet=exact,neumannFacets=N,neumann=6, ...
        robinFacets=R,robin=@robinValue,robinCoefficient=2);
    [solution,report]=mdemat.application.elliptic.solveElliptic(problem,space);
    name=char(names(k));spaces.(name)=space;solutions.(name)=solution;reports.(name)=report;
    % Independent positive physical quadrature; this is not a coefficient norm.
    plan=mdemat.common.fem.samplingPlan(space,max(5,options.degree+2));
    values=mdemat.common.fem.sampleField(space,solution.U,plan,valueLayout="fieldsFirst");
    assessment=mdemat.utils.analyze.weightedError(values,exact(plan.Coordinates),plan.Weights);
    errors(k,:)=[assessment.L1,assessment.L2,assessment.LInf];dofs(k)=space.NGlobalDofs;
    if options.plot
        display=mdemat.common.fem.interiorSamplingPlan(space,mdemat.utils.visual.samplingResolution(options.degree),closedCells=true);
        sampled=mdemat.common.fem.sampleField(space,solution.U,display,valueLayout="fieldsFirst");
        view=mdemat.data.sample.fieldSamples(sampled,coordinates=display.Coordinates);
        if isfield(display,'Connectivity'),view.Connectivity=display.Connectivity;end
        graph=mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
        view.Mesh=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
        data.(name)=struct('Type','numeric','Data',struct('U',view));
        modes=["1d","2d","points"];
        panel=struct('Mode',modes(d),'Field','U','ComponentId',1,'DatasetIds',names(k));
        layouts(k)=struct('Name',names(k),'Size',[1,1],'Panels',panel);
    end
end
accuracy=table(names,dofs,errors(:,1),errors(:,2),errors(:,3), ...
    'VariableNames',{'Method','Dofs','L1','L2','LInf'});
accuracy.Properties.UserData=struct('Equation','-div(K*grad(u))+b.grad(u)+c*u=f', ...
    'Field','u','ComponentIds',1,'Dimension',d,'MeshType',options.meshType, ...
    'SpatialNorm','physical positive quadrature','Reference','1+sum(x_j^2)', ...
    'Scope','Quadratic manufactured-solution patch; LInf is over quadrature samples');
result=struct('Version','1.0.0','Mesh',mesh,'Spaces',spaces,'Solutions',solutions,'Reports',reports, ...
    'Tables',struct('Accuracy',accuracy),'Manifest',struct(),'Visualization',[]);
if options.plot
    result.Visualization=mdemat.utils.visual.Visualizer(layouts);result.Visualization.render(data);
end
if strlength(options.outputDirectory)>0
    result.Manifest=mdemat.utils.io.writeTables(options.outputDirectory,result.Tables,prefix="general_elliptic", ...
        metadata=struct('Version','1.0.0','Study','anisotropicEllipticExample', ...
        'Dimension',d,'MeshType',options.meshType),createDirectory=true,overwrite=options.overwrite);
end
result=mdemat.common.execution.exampleResult("elliptic","accuracy",options.meshType, ...
    solution=result.Solutions,tables=result.Tables,report=result.Reports,manifest=result.Manifest, ...
    visualization=result.Visualization,details=result);
result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
result.Details.Options=optionInfo;

end

function K=conductivity(X)
d=size(X,1);K=zeros(d,d,size(X,2));
for j=1:d,K(j,j,:)=2+X(j,:);end
end
function value=robinValue(X)
% On each remaining cube face, outward n.K.grad(u) is zero at x_j=0
% and six at x_j=1. Facet quadrature points lie within their face interiors.
value=2*(1+sum(X.^2,1))+6*sum(abs(X(2:end,:)-1)<1e-12,1);
end
function [D,N,R]=boundarySets(space)
ids=find(space.Topology.Facets.IsBoundary).';X=zeros(space.NDims,numel(ids));
for k=1:numel(ids),X(:,k)=mean(space.Topology.Entities{space.NDims}(ids(k)).Vertices,2);end
D=ids(abs(X(1,:))<1e-12);N=ids(abs(X(1,:)-1)<1e-12);R=setdiff(ids,[D,N],'stable');
end
