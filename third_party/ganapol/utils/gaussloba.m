function [x,w] = gaussloba(n,a,b,normalized)
%GAUSSLOBA Column Gauss-Lobatto nodes, retaining the historic descending order.
%   Normalized weights integrate an interval average; unnormalized weights
%   integrate the oriented interval [a,b]. The one-node extension is its
%   midpoint. A zero interval has zero unnormalized integral and no average.
arguments
    n (1,1) double {mustBeFinite,mustBePositive,mustBeInteger}
    a (1,1) double {mustBeFinite,mustBeReal} = -1
    b (1,1) double {mustBeFinite,mustBeReal} = 1
    normalized (1,1) logical = true
end
assert(n<=4096,'mdemat:ganapol:QuadratureBudget', ...
    'The retained Lobatto helper supports at most 4096 nodes.');
assert(~normalized || a~=b,'mdemat:ganapol:DegenerateAverage', ...
    'An interval average requires distinct endpoints.');
geometry=mdemat.data.geometry.Orthotope([min(a,b),max(a,b)]);
rule=mdemat.common.integrate.GaussLobattoRule(1);
[x,w]=rule.generate(geometry,n);
x=x(:);w=w(:);
if a<=b, x=flipud(x);w=flipud(w); else, w=-w; end
if normalized, w=w/(b-a); end
end
