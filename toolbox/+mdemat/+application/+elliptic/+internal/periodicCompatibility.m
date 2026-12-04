function result = periodicCompatibility(space, force, tolerance)
%PERIODICCOMPATIBILITY Scale-relative physical zero-integral condition.
weights = space.integrationWeights();
if ~isnumeric(force) || ~isequal(size(force),[space.NGlobalDofs,1]) || any(~isfinite(force),'all')
    error('mdemat:elliptic:InvalidForce','Force must represent one finite scalar coefficient field.');
end
% Component pivots avoid abs(complex(realmax,realmax)) overflow. Both
% normalized factors remain O(1), even if the physical product is too large.
weightScale = max([abs(real(weights));abs(imag(weights))],[],'all');
forceScale = max([abs(real(force));abs(imag(force))],[],'all');
normalizedWeights = weights; normalizedForce = force;
if weightScale > 0, normalizedWeights = weights/weightScale; end
if forceScale > 0, normalizedForce = force/forceScale; end
normalizedIntegral = normalizedWeights.'*normalizedForce;
normalizedScale = norm(normalizedWeights,1)*norm(normalizedForce,Inf);
normalizedBound = tolerance*normalizedScale;
if ~isfinite(normalizedIntegral) || ~isfinite(normalizedScale) || abs(normalizedIntegral) > normalizedBound
    error('mdemat:elliptic:IncompatiblePeriodicForce', ...
        'Periodic Poisson requires zero physical forcing integral (scaled defect %s, allowed %g).', ...
        mat2str(normalizedIntegral,17),normalizedBound);
end
% Raw physical diagnostics may be unrepresentable. Acceptance uses only the
% scaled identity above; the scales are retained to interpret that diagnostic.
value = weights.'*force;
scale = norm(weights,1)*norm(force,Inf);
result = struct('Integral',value,'Scale',scale,'Tolerance',tolerance,'AllowedDefect',tolerance*scale, ...
    'ScaledIntegral',normalizedIntegral,'ScaledScale',normalizedScale, ...
    'ScaledAllowedDefect',normalizedBound,'WeightComponentScale',weightScale,'ForceComponentScale',forceScale);
end
