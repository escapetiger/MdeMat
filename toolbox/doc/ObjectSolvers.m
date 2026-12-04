function result=ObjectSolvers()
%OBJECTSOLVERS Reusable algorithm objects, explicit mathematics and ownership.
%   Returns bounded Poisson and heat results without figures or files.
%   Public objects own meaningful spatial caches and temporal method memory;
%   arrays/structs describe problems and results. No universal Solver parent
%   or custom State is required. See NumericalProcesses for ODE/DAE contracts.

mesh=mdemat.data.mesh.Grid.uniform([0,1],4);
dg=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(1,2));
poisson=mdemat.application.elliptic.LdgPoissonSolver(dg);
problem=mdemat.application.elliptic.poissonProblem(-2, ...
    boundaryType="dirichlet",boundaryValue=@(X)X(1,:).^2);
[potential,firstReport]=poisson.solve(problem);
% Same space, boundary type and method: reuse operators and factorization.
problem=mdemat.application.elliptic.poissonProblem(0, ...
    boundaryType="dirichlet",boundaryValue=3);
[constant,secondReport]=poisson.solve(problem);

h1=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",2));
initial=mdemat.common.fem.interpolateField(h1,@(X)X(1,:,:).^2);
heat=mdemat.application.parabolic.HeatSolver(h1,method="be");
% Exact u=t+x^2: u_t-u_xx=-1. The time-dependent lift includes -M*gdot.
[temperature,heatReport]=heat.solve(initial,.02,dt=.01,source=-1, ...
    dirichletTime=@(t,X)t+X(1,:,:).^2, ...
    dirichletTimeDerivative=@(~,X)ones(size(X(1,:,:))));
expected=mdemat.common.fem.interpolateField(h1,@(X).02+X(1,:,:).^2);

nodes=cos((0:8)'*pi/8);queries=linspace(-1,1,25)';
interpolator=mdemat.common.interpolate.BarycentricInterpolator(nodes);
interpolator.prepare(queries);
values=interpolator.evaluate(nodes.^4);
result=struct('Poisson',potential,'Constant',constant, ...
    'FirstPoissonReport',firstReport,'RepeatedPoissonReport',secondReport, ...
    'Heat',temperature,'HeatReport',heatReport,'AcceptedTime',heat.Time, ...
    'HeatError',norm(temperature.U-expected,Inf), ...
    'InterpolationError',norm(values-queries.^4,Inf));
end
