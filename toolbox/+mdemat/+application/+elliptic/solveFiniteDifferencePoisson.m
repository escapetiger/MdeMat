function [solution,report] = solveFiniteDifferencePoisson(grid,forcing,boundaries,options)
%SOLVEFINITEDIFFERENCEPOISSON Solve -kappa*Delta u=f by nodal differences.
%   Grid uses Cartesian stencils in ndgrid order. Triangulation uses vertex
%   generalized differences, controlled by polynomialDegree/neighborCount.
%   FORCING is N-by-q. BOUNDARIES are numerical face records
%   accepted by common.fdm.boundaryRows. Pure Dirichlet equations use proper
%   row-and-column elimination; mixed equations use explicit row replacement.
%   For singular systems declare actual left/right nullspaces and G*u=c.
%   Ghost boundaryData{j} is tangential-line-by-face-by-field in plan order.
%   Ghost closures are Cartesian only. On a periodic simplex mesh, obtain
%   unique-node coordinates from GeneralizedLaplacianOperator.Plan.Points;
%   the result's VertexToNode maps physical mesh vertices to unknown rows.
arguments
    grid (1,1) {mustBeA(grid,{'mdemat.data.mesh.Grid','mdemat.data.mesh.Triangulation'})}
    forcing (:,:) double {mustBeFinite}
    boundaries (1,:) struct = struct('Axis',{},'Side',{},'Alpha',{},'Beta',{},'Values',{})
    options.kappa (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1
    options.location (1,:) string = "node"
    options.periodic (1,:) logical = false
    options.widths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 3
    options.boundaryWidths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
    options.axisClosures (1,:) cell = {}
    options.boundaryData (1,:) cell = {}
    options.faceMasks (1,:) cell = {}
    options.leftNullspace (:,:) double {mustBeFinite} = zeros(0,0)
    options.rightNullspace (:,:) double {mustBeFinite} = zeros(0,0)
    options.gauge (:,:) double {mustBeFinite} = zeros(0,0)
    options.gaugeValues (:,:) double {mustBeFinite} = zeros(0,0)
    options.residualTolerance (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1e-9
    options.operator = []
    options.polynomialDegree (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 2
    options.neighborCount (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end

solver=mdemat.application.elliptic.FiniteDifferencePoissonSolver(grid,operator=options.operator);
options=rmfield(options,'operator');args=namedargs2cell(options);
[solution,report]=solver.solve(forcing,boundaries,args{:});
end
