function value = weightedNorm(factors)
%WEIGHTEDNORM Physical Frobenius norm of U*S*V' without dense expansion.
%   For Mx=Cx'*Cx and Mv=Cv'*Cv, compute ||Rx*S*Rv'||_F after weighted
%   QR. Binary gauge balancing avoids an overflowing intermediate product
%   when the represented field itself is finite. This is a floating-point
%   norm evaluation, not an error certificate for arbitrary factor gauges.
arguments
    factors (1,1) mdemat.data.lowrank.MatrixFactors
end
if factors.Rank == 0, value = 0; return; end
[U,S,V] = rangeBalancedFactors(factors.U,factors.S,factors.V);
[~,Rx] = mdemat.common.linalg.weightedQr(U,factors.LeftMetric);
[~,Rv] = mdemat.common.linalg.weightedQr(V,factors.RightMetric);
value = norm(balancedCore(Rx,S,Rv'),'fro');
end
