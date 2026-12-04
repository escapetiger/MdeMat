function [solution,report] = solveFiniteDifferenceReactionDiffusion(grid,forcing,reaction,reactionDerivative,boundaries,options)
%SOLVEFINITEDIFFERENCEREACTIONDIFFUSION Solve -kappa*Delta u+R(u)=f.
%   REACTION maps the full N-by-1 field to N-by-1 values. Its derivative
%   returns an N-vector of diagonal entries or an N-by-N sparse Jacobian.
%   Dirichlet values are eliminated; row-replaced boundary equations receive
%   no reaction term. Nonlinear iteration is common.optimize.solveNewton.
%   Grid selects Cartesian differences; Triangulation selects polynomial
%   generalized differences, with polynomialDegree/neighborCount controls.
%   Periodic duplicate vertices share the operator Plan's unique-node rows.
arguments
    grid (1,1) {mustBeA(grid,{'mdemat.data.mesh.Grid','mdemat.data.mesh.Triangulation'})}
    forcing (:,1) double {mustBeFinite}
    reaction (1,1) function_handle
    reactionDerivative (1,1) function_handle
    boundaries (1,:) struct = struct('Axis',{},'Side',{},'Alpha',{},'Beta',{},'Values',{})
    options.kappa (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1
    options.initial (:,1) double {mustBeFinite} = zeros(size(forcing))
    options.periodic (1,:) logical = false
    options.widths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 3
    options.boundaryWidths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
    options.fTol (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1e-10
    options.maxIter (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 40
    options.operator = []
    options.polynomialDegree (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 2
    options.neighborCount (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end

solver=mdemat.application.elliptic.FiniteDifferenceReactionDiffusionSolver(grid,operator=options.operator);
options=rmfield(options,'operator');args=namedargs2cell(options);
[solution,report]=solver.solve(forcing,reaction,reactionDerivative,boundaries,args{:});
end
