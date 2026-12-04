function [value,tolerance] = scalarMoment(U,S,V,left,right)
if isempty(left), value=[]; tolerance=[]; return; end
if ~any(S,'all'), value=0; tolerance=0; return; end
[U,S,V] = rangeBalancedFactors(U,S,V);
p=U'*left; q=V'*right;
value=balancedCore(p',S,q);
if ~isfinite(value)
    error('mdemat:lowrank:MomentRange','The requested scalar moment is not finite at this factor gauge.');
end
% Product-of-norms scale includes cancellation in the scalar functional.
% Logarithms retain this scale even when the norm product exceeds realmax.
logScale=logFrobenius(p)+logFrobenius(S)+logFrobenius(q);
dimension=max([size(U,1),size(V,1),size(S),1]);
tolerance=max(realmin*eps,exp(logScale+log(100*dimension*eps)));
end

function value=logFrobenius(matrix)
scale=max(max(abs(real(matrix)),abs(imag(matrix))),[],'all');
if isempty(scale) || scale==0, value=-Inf; return; end
value=log(scale)+log(norm(matrix/scale,'fro'));
end

