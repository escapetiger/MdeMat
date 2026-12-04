function problem=specularTransportProblem(velocities,initial,options)
%SPECULARTRANSPORTPROBLEM Discrete-velocity transport in a reflecting box.
%   f_j,t + v_j.grad(f_j)=0, with f_j=f_partner(j) on each axis wall.
%   Velocities are physical Cartesian columns (dimension-by-velocity).
%   Their set must be closed under every coordinate reflection. Positive
%   velocity-quadrature weights must agree across reflection partners.
%   Numeric initial data are velocity-by-1 constants; Initial(X) returns
%   velocity-by-point values. Spatial scalar FE coefficients become one
%   independent field column per velocity, with spatial DOFs varying fastest.
%   The solver initializes by physical L2 projection; derivative-dual elements
%   therefore require no artificial Gradient/Hessian data for this model.
%   This model is distinct from the single-velocity scalar advectionProblem.
arguments
    velocities double {mustBeReal,mustBeFinite}
    initial
    options.weights (:,1) double {mustBeReal,mustBeFinite,mustBePositive} = ones(size(velocities,2),1)
end
mdemat.common.geometry.reflectionPartners(velocities,weights=options.weights);
velocities=full(velocities);weights=full(options.weights);
nv=size(velocities,2);
if ~(isa(initial,'function_handle')&&isscalar(initial))&& ...
        ~(isnumeric(initial)&&isequal(size(initial),[nv,1])&&all(isfinite(initial),'all'))
    error('mdemat:hyperbolic:SpecularInitial', ...
        'Initial must be a finite velocity-by-1 constant or Initial(X) returning velocity-by-point samples.');
end
if isnumeric(initial),initial=double(initial);end
problem=struct('Type',"mdemat.specularTransportProblem",'Velocity',velocities, ...
    'Initial',initial,'BoundaryType',"reflecting",'BoundaryValue',[], ...
    'VelocityWeights',weights);
end
