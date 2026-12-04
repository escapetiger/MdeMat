function result=ProjectMethodExtensions()
%PROJECTMETHODEXTENSIONS Actual specialized methods through complete consumers.
%   The doc/+projectmethods classes override one real numerical
%   or observation stage. Open their source to locate the modified formula.
%   Each parent owns preparation, finite/shape checks, cache identity and
%   publication; specialized methods must establish their own mathematics.
%   Independent stencil weights, local contractions and array operations
%   remain functions. There is no cross-method Operator or Solver hierarchy.
root=fileparts(fileparts(mfilename('fullpath')));old=path;
guard=onCleanup(@()path(old));addpath(fullfile(root,'doc'));
grid=mdemat.data.mesh.Grid.uniform([0,1],8);x=grid.Vertices{1}(:);
operator=projectmethods.ScaledLaplacian(grid);
operatorError=norm(operator.apply(x.^2)-4,Inf);
solver=mdemat.application.elliptic.FiniteDifferencePoissonSolver(grid,operator=operator);
boundaries=struct('Axis',{1,1},'Side',{"lower","upper"},'Alpha',{1,1},'Beta',{0,0},'Values',{0,0});
solution=solver.solve(2*ones(size(x)),boundaries);
poissonError=norm(solution.Values-.5*x.*(1-x),Inf);
space=mdemat.common.fem.Space(grid,mdemat.common.fem.lagrangeElement('interval',1));
reference=mdemat.common.fem.MassForm(space);variant=projectmethods.ScaledMassForm(space);
mass=reference.assemble();twice=variant.assemble();u=(1:space.NGlobalDofs).';
formError=norm(twice-2*mass,'fro');actionError=norm(variant.apply(u)-2*mass*u,Inf);
monitor=projectmethods.CountingMonitor();method=mdemat.common.ode.Exrk4Integrator();
[value,report]=method.solve(struct('Linear',-1),1,[0,.1],dt=.05,runtime=monitor);
result=struct('OperatorError',operatorError,'PoissonError',poissonError, ...
    'MassFormError',formError,'MassActionError',actionError, ...
    'AcceptedSteps',report.AcceptedSteps,'MemorySamples',monitor.Samples, ...
    'ReportedSteps',monitor.snapshot().AcceptedStep,'OdeValue',value, ...
    'ActualSpatialMethod',class(solver.SpatialOperator),'ActualMonitor',class(monitor));
end
