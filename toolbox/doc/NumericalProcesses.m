function result = NumericalProcesses()
%NUMERICALPROCESSES Native numerical values, ordinary ODEs, DAEs and interpolation.
%   All examples are silent and bounded, without figures or automatic files.
%   Add the installed toolbox's doc folder to call this guide. Mathematical
%   kernels also work directly: no custom State or Scheme is required.

% Ordinary ODE: each column is an independent field sharing M and L.
problem=struct('Mass',eye(2),'Linear',diag([-1,-2]),'Method',"exrk4");
initial=[1,2;3,4];
ordinaryIntegrator=mdemat.common.ode.createIntegrator("exrk4");
[ordinary,ordinaryReport]=ordinaryIntegrator.solve(problem,initial,[0,.2],dt=.025);

% Product mass has different mathematics: q=(1+t)*u, q'=0, hence u=1/(1+t).
[conserved,q0,readout]=mdemat.common.ode.conservedProblem( ...
    struct('Mass',@(t)1+t,'Rhs',@(~,u)zeros(size(u))),1,0);
[q,conservedReport]=ordinaryIntegrator.solve(conserved,q0,[0,.2],dt=.025);
conservedValue=readout(.2,q);

% DAE: x'=-x with the algebraic constraint z=x^2. Both initial values and
% derivatives satisfy R=0. The differential/algebraic row partition is explicit.
daeProblem=struct('Residual',@(~,y,d)[d(1)+y(1);y(2)-y(1)^2], ...
    'Jacobian',@daeJacobian,'DifferentialVariables',[true;false], ...
    'DifferentialEquations',[true;false]);
daeIntegrator=mdemat.common.dae.createIntegrator("be");
[constrained,daeReport]=daeIntegrator.solve(daeProblem,[1;1],[-1;-2],[0,.2],dt=.025);

% Generic static process: the problem need not contain a mesh or a space.
algebraic=struct('A',[3,1;1,2],'b',[1;4]);
algorithm=struct('Solve',@linearSolve);
[static,staticReport]=mdemat.common.execution.solve(algebraic,algorithm);

% Polynomial interpolation is separate from least squares and projection.
nodes=cos((0:8)'*pi/8);interpolator=mdemat.common.interpolate.BarycentricInterpolator(nodes);
queries=linspace(-1,1,25)';
interpolator.prepare(queries);
interpolated=interpolator.evaluate(nodes.^4);
result=struct('Ordinary',ordinary,'OrdinaryReport',ordinaryReport, ...
    'Conserved',conservedValue,'ConservedReport',conservedReport, ...
    'Constrained',constrained,'DaeReport',daeReport, ...
    'Static',static,'StaticReport',staticReport, ...
    'Queries',queries,'Interpolated',interpolated);
end

function [Ry,Rd]=daeJacobian(~,y,~)
Ry=[1,0;-2*y(1),1];Rd=[1,0;0,0];
end

function [u,report]=linearSolve(problem,~)
u=problem.A\problem.b;
report=struct('ResidualNorm',norm(problem.A*u-problem.b),'Converged',true);
end
