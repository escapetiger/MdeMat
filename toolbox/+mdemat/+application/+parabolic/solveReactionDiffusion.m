function [solution,report,history,solver]=solveReactionDiffusion(problem,space,finalTime,options)
%SOLVEREACTIONDIFFUSION Construct one actual conforming or LDG diffusion method.
% K/rho/c/alpha samples are real and coercive. Mixed boundary fluxes use
% n.K.grad(u)=gN and n.K.grad(u)+alpha*u=gR. Strong time-dependent H1 data
% additionally requires explicit g_t; weak LDG boundary data does not.
arguments
    problem (1,1) struct
    space (1,1) mdemat.common.fem.Space
    finalTime (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = finalTime/100
    options.method (1,1) string = "be"
    options.integrator = []
    options.penalty (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 1
    options.quadratureDegree = []
    options.storeHistory (1,1) logical = false
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
    options.observer = []
    options.stop = []
    options.maxAcceptedSteps (1,1) double {mustBeNonnegative} = Inf
end
required={'Type','Coefficient','Initial','Density','Reaction','Source','SourceTime','BoundaryType', ...
    'DirichletFacets','Dirichlet','DirichletTime','DirichletTimeDerivative', ...
    'NeumannFacets','Neumann','NeumannTime','RobinFacets','RobinCoefficient','Robin','RobinTime'};
if ~isequal(sort(fieldnames(problem)),sort(required.'))|| ...
        ~isequal(problem.Type,"mdemat.reactionDiffusionProblem")
    error('mdemat:parabolic:InvalidProblem','Use reactionDiffusionProblem for the general diffusion model.');
end
% Revalidate mutable model data at the public boundary, rather than trusting
% a struct Type marker as a permanent certificate.
problem=mdemat.application.parabolic.reactionDiffusionProblem(problem.Coefficient,problem.Initial, ...
    density=problem.Density,reaction=problem.Reaction,source=problem.Source,sourceTime=problem.SourceTime, ...
    boundaryType=problem.BoundaryType,dirichletFacets=problem.DirichletFacets,dirichlet=problem.Dirichlet, ...
    dirichletTime=problem.DirichletTime,dirichletTimeDerivative=problem.DirichletTimeDerivative, ...
    neumannFacets=problem.NeumannFacets,neumann=problem.Neumann,neumannTime=problem.NeumannTime, ...
    robinFacets=problem.RobinFacets,robinCoefficient=problem.RobinCoefficient,robin=problem.Robin,robinTime=problem.RobinTime);
facets=problem.DirichletFacets;boundaryType="mixed";
if problem.BoundaryType=="dirichlet"&&isempty(facets)
    facets=setdiff(find(space.Topology.Facets.IsBoundary).',[problem.NeumannFacets,problem.RobinFacets]);
elseif problem.BoundaryType=="periodic"
    boundaryType="periodic";facets=[];
end
initial=space.fit(problem.Initial);
args=struct('dt',options.dt,'source',problem.Source,'sourceTime',problem.SourceTime, ...
    'dirichlet',problem.Dirichlet,'dirichletTime',problem.DirichletTime, ...
    'neumann',problem.Neumann,'neumannTime',problem.NeumannTime, ...
    'robin',problem.Robin,'robinTime',problem.RobinTime,'storeHistory',options.storeHistory, ...
    'runtime',options.runtime,'observer',options.observer,'stop',options.stop,'maxAcceptedSteps',options.maxAcceptedSteps);
if space.Conformity=="H1"
    check=@(data,kind)mdemat.application.internal.positiveCoefficient(data,space.NDims,kind);
    solver=mdemat.application.parabolic.HeatSolver(space,coefficient=check(problem.Coefficient,"diffusion"), ...
        density=check(problem.Density,"density"),reaction=check(problem.Reaction,"reaction"), ...
        robinFacets=problem.RobinFacets,robinCoefficient=check(problem.RobinCoefficient,"Robin"), ...
        method=options.method,integrator=options.integrator,quadratureDegree=options.quadratureDegree);
    args.dirichletFacets=facets;args.dirichletTimeDerivative=problem.DirichletTimeDerivative;
    args.neumannFacets=problem.NeumannFacets;
    if boundaryType=="periodic"
        partners=mdemat.custom.dg.internal.recipePeriodicPartners(space,'periodic');
        ids=find(partners>(1:numel(partners)).');
        args.constraints=mdemat.common.fem.periodicConstraints(space,[ids.';partners(ids).']);
    end
elseif space.Conformity=="L2"
    solver=mdemat.application.parabolic.LdgReactionDiffusionSolver(space,coefficient=problem.Coefficient, ...
        density=problem.Density,reaction=problem.Reaction,boundaryType=boundaryType, ...
        dirichletFacets=facets,neumannFacets=problem.NeumannFacets, ...
        robinFacets=problem.RobinFacets,robinCoefficient=problem.RobinCoefficient, ...
        penalty=options.penalty,quadratureDegree=options.quadratureDegree, ...
        method=options.method,integrator=options.integrator);
else
    error('mdemat:parabolic:Conformity','Choose a scalar H1 conforming or L2 discontinuous space.');
end
parameters=namedargs2cell(args);[solution,report,history]=solver.solve(initial,finalTime,parameters{:});
end
