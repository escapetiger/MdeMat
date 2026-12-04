function [solution,report] = solveFiniteDifferenceHeat(grid,initial,finalTime,boundaries,options)
%SOLVEFINITEDIFFERENCEHEAT Solve u_t=kappa*Delta u+f using common.ode.
%   Nonperiodic faces are static Dirichlet values; periodic axes are declared
%   explicitly. Temporal integration reuses the registered ODE algorithms.
%   Grid uses Cartesian differences; Triangulation uses polynomial generalized
%   differences. Periodic nodes follow GeneralizedLaplacianOperator.Plan.Points.
%   Backward Euler is the default. Polynomial consistency of generalized
%   weights does not certify dissipativity or temporal stability; assess the
%   chosen stencil and time method together for each mesh family.
arguments
    grid (1,1) {mustBeA(grid,{'mdemat.data.mesh.Grid','mdemat.data.mesh.Triangulation'})}
    initial (:,:) double {mustBeFinite}
    finalTime (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    boundaries (1,:) struct = struct('Axis',{},'Side',{},'Alpha',{},'Beta',{},'Values',{})
    options.kappa (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1
    options.forcing (:,:) double {mustBeFinite} = zeros(size(initial))
    options.periodic (1,:) logical = false
    options.widths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 3
    options.boundaryWidths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
    options.dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = finalTime/100
    options.method (1,1) string = "be"
    options.integrator = []
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
    options.observer = []
    options.stop = []
    options.maxAcceptedSteps (1,1) double = Inf
    options.operator = []
    options.polynomialDegree (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 2
    options.neighborCount (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end

solver=mdemat.application.parabolic.FiniteDifferenceHeatSolver(grid,operator=options.operator);
options=rmfield(options,'operator');args=namedargs2cell(options);
[solution,report]=solver.solve(initial,finalTime,boundaries,args{:});
end
