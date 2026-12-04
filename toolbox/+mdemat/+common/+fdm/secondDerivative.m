function [L,x,boundaryLift,h] = secondDerivative(n,bounds,options)
%SECONDDERIVATIVE Uniform 1D +d^2/dx^2 stencil with explicit boundary lift.
%   Dirichlet: n interior nodes; u_xx=L*u+boundaryLift*[gLeft;gRight].
%   Periodic: n distinct nodes, no repeated endpoint and zero boundary lift.
%   MaxNodes bounds construction storage before arrays or sparse pointers exist.
arguments
    n (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive}
    bounds (1,2) double {mustBeReal,mustBeFinite}
    options.boundary (1,1) string {mustBeMember(options.boundary,["dirichlet","periodic"])} = "dirichlet"
    options.maxNodes (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 1e6
end
if bounds(2)<=bounds(1),error('mdemat:fdm:InvalidDomain','Domain endpoints must increase.');end
if n>options.maxNodes || n>flintmax-1,error('mdemat:fdm:Capacity','The node count exceeds the explicit construction budget.');end
periodic=options.boundary=="periodic";
if periodic && n<3,error('mdemat:fdm:PeriodicSize','Periodic centered stencils require at least three nodes.');end
parts=n+~periodic;
h=2*((bounds(2)/2-bounds(1)/2)/parts);
if periodic,fractions=(0:n-1)'/parts;else,fractions=(1:n)'/parts;end
x=(1-fractions)*bounds(1)+fractions*bounds(2);
coefficient=(1/h)/h;
if ~isfinite(h) || h<=0 || ~isfinite(2*coefficient) || coefficient<=0 || ...
        any(~isfinite(x)) || any(diff(x)<=0) || ...
        x(end)>=bounds(2) || ~periodic && x(1)<=bounds(1)
    error('mdemat:fdm:UnrepresentableGrid','The physical grid or stencil cannot be represented at this floating scale.');
end
e=ones(n,1);
L=spdiags([e,-2*e,e],-1:1,n,n)*coefficient;
boundaryLift=sparse(n,2);
if periodic,L(1,n)=coefficient;L(n,1)=coefficient;
else,boundaryLift(1,1)=coefficient;boundaryLift(n,2)=coefficient;end
end
