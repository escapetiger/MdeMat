function [solution,report]=solveElliptic(problem,space,options)
%SOLVEELLIPTIC Compose an actual H1/nonconforming/weighted-LDG elliptic method.
%   The factory chooses a concrete method family. Repeated solves should use
%   the corresponding solver object directly to retain its owned operators.
arguments
    problem (1,1) struct
    space (1,1) mdemat.common.fem.Space
    options.method (1,1) string {mustBeMember(options.method,["auto","conforming","nonconforming","ldg"])} = "auto"
    options.quadratureDegree = []
    options.tolerance (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1e-10
    options.linearSolver = []
    options.penalty (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 1
end
required={'Type';'Force';'Coefficient';'Reaction';'Drift';'BoundaryType';'DirichletFacets'; ...
    'Dirichlet';'NeumannFacets';'Neumann';'RobinFacets';'Robin';'RobinCoefficient';'MeanValue'};
if ~isequal(sort(fieldnames(problem)),sort(required))||~isequal(problem.Type,"mdemat.ellipticProblem")
    error('mdemat:elliptic:InvalidProblem','Use ellipticProblem to construct the general elliptic schema.');
end
p=mdemat.application.elliptic.ellipticProblem(problem.Force,coefficient=problem.Coefficient, ...
    reaction=problem.Reaction,drift=problem.Drift,boundaryType=problem.BoundaryType, ...
    dirichletFacets=problem.DirichletFacets,dirichlet=problem.Dirichlet, ...
    neumannFacets=problem.NeumannFacets,neumann=problem.Neumann, ...
    robinFacets=problem.RobinFacets,robin=problem.Robin,robinCoefficient=problem.RobinCoefficient,meanValue=problem.MeanValue);
method=options.method;
if method=="auto"
    if space.Conformity=="H1"
        method="conforming";
    elseif space.Conformity=="nonconformingH1"
        method="nonconforming";
    elseif space.Conformity=="L2"
        method="ldg";
    else
        error('mdemat:elliptic:Conformity','A scalar H1, nonconforming H1 or L2 space is required.');
    end
end
args={'coefficient',p.Coefficient,'reaction',p.Reaction,'drift',p.Drift, ...
    'robinCoefficient',p.RobinCoefficient,'quadratureDegree',options.quadratureDegree, ...
    'tolerance',options.tolerance,'linearSolver',options.linearSolver};
switch method
    case "conforming",solver=mdemat.application.elliptic.ConformingEllipticSolver(space,args{:});
    case "nonconforming",solver=mdemat.application.elliptic.NonconformingEllipticSolver(space,args{:});
    case "ldg",solver=mdemat.application.elliptic.LdgEllipticSolver(space,args{:},boundaryType=p.BoundaryType,penalty=options.penalty);
end
D=p.DirichletFacets;constraints=[];
if p.BoundaryType=="dirichlet"&&isempty(D),D=find(space.Topology.Facets.IsBoundary).';end
if p.BoundaryType=="periodic"&&method~="ldg"
    partners=mdemat.custom.dg.internal.recipePeriodicPartners(space,"periodic");
    ids=find(partners>(1:numel(partners)).');
    constraints=mdemat.common.fem.periodicConstraints(space,[ids.';partners(ids).']);
end
[solution,report]=solver.solve(p.Force,dirichletFacets=D,dirichlet=p.Dirichlet, ...
    neumannFacets=p.NeumannFacets,neumann=p.Neumann,robinFacets=p.RobinFacets,robin=p.Robin, ...
    constraints=constraints,meanValue=p.MeanValue);
end
