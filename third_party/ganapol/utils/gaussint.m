function value = gaussint(integrand, a, b, n)
%GAUSSINT Oriented Gauss-Legendre integration with n scalar sample calls.
%   Reversing the endpoints changes the sign of the integral. The underlying
%   gausslegd rule still receives an ordered interval and positive measure.
%   Nonzero intervals retain the numeric array shape returned by integrand.
%   A zero interval returns scalar double zero without evaluating integrand;
%   its output shape cannot be inferred without invoking the callback.
validateattributes(n, {'double'}, {'scalar', 'positive', 'integer', 'finite'});
validateattributes(a, {'double'}, {'scalar', 'finite', 'real'});
validateattributes(b, {'double'}, {'scalar', 'finite', 'real'});
if a == b
    value = 0;
    return;
end
[nodes, weights] = gausslegd(n, min(a, b), max(a, b), false);
value = 0;
for index = 1:numel(nodes)
    value = value + weights(index) * integrand(nodes(index));
end
if b < a
    value = -value;
end
end
