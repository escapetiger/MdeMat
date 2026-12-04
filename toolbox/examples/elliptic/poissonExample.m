function result=poissonExample(options)
%POISSONEXAMPLE One sine-mode Dirichlet problem with selectable discretization.
%   -Delta u=2*pi^2*sin(pi*x)*sin(pi*y) on [0,1]^2, with u=0 on
%   the boundary. method="fdm", "h1" or "ldg" changes the numerical
%   discretization, never the forcing, boundary data or exact solution.
%   degree applies to the finite-element methods. The default FDM route
%   retains its original nodal maximum-error contract; FEM errors use
%   independent positive physical quadrature and state that distinction.
arguments
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.plot (1,1) logical
    options.outputDirectory (1,1) string
    options.overwrite (1,1) logical
    options.resolution (1,2) double {mustBeInteger,mustBeFinite,mustBePositive}
    options.method (1,1) string {mustBeMember(options.method,["fdm","h1","ldg"])}
    options.degree double {mustBeScalarOrEmpty,mustBeInteger,mustBeFinite,mustBePositive}
    options.configFile (1,1) string
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath));
addpath(fileparts(fileparts(mfilename('fullpath'))));
if options.method=="fdm"&&~isempty(options.degree)
    error('mdemat:example:InapplicableDegree','degree is a finite-element parameter; omit it for method="fdm".');
end
definition=struct('Equation',"-Delta u=2*pi^2*sin(pi*x)*sin(pi*y)", ...
    'Domain',[0,1,0,1],'Boundary',"Homogeneous Dirichlet", ...
    'Exact',"sin(pi*x)*sin(pi*y)");
referenceSource=mdematstudy.referenceSource(@(X)sin(pi*X(1,:)).*sin(pi*X(2,:)));
if options.method~="fdm"
    if isempty(options.degree),options.degree=1;end
    mesh=mdemat.common.geometry.boxMesh(definition.Domain,options.resolution, ...
        type=options.meshType,seed=options.meshSeed);
    type="quadrilateral";if options.meshType=="unstructured",type="triangle";end
    if options.method=="h1"
        element=mdemat.common.fem.lagrangeElement(type,options.degree);
    else
        element=mdemat.common.fem.modalElement(type,options.degree);
    end
    space=mdemat.common.fem.Space(mesh,element);
    exact=@(X)sin(pi*X(1,:)).*sin(pi*X(2,:));
    problem=mdemat.application.elliptic.ellipticProblem(@(X)2*pi^2*exact(X),dirichlet=0);
    [solution,report]=mdemat.application.elliptic.solveElliptic(problem,space);
    result=mdematstudy.finishFemProblemExample("poisson",space,solution,report,exact,options);
    result.Details.ProblemDefinition=definition;
    result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
    result.Details.Options=optionInfo;
    return;
end
[mesh,operator,points]=mdematstudy.fdmExampleMesh([0,1,0,1],options.resolution, ...
    meshType=options.meshType,meshSeed=options.meshSeed);
exact=sin(pi*points(1,:).').*sin(pi*points(2,:).');forcing=2*pi^2*exact;
face=@(axis,side)struct('Axis',axis,'Side',side,'Alpha',1,'Beta',0,'Values',0);
bc=[face(1,"lower"),face(1,"upper"),face(2,"lower"),face(2,"upper")];
owner=mdemat.application.elliptic.FiniteDifferencePoissonSolver(mesh,operator=operator);
[solution,report]=owner.solve(forcing,bc);
result=mdematstudy.finishFdmExample("poisson",owner,solution,report,exact,points,options);
result.Details.ProblemDefinition=definition;
result.Details.Discretization="fdm";
result.Details.Solver=struct('Method',"fdm",'Class',string(class(owner)));
result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
result.Details.Options=optionInfo;
end
