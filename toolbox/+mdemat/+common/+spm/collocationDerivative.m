function D=collocationDerivative(basis,nodes,multiIndex)
%COLLOCATIONDERIVATIVE Unique square full-rank spectral nodal derivative.
%   V(q,j)=phi_j(x_q), D*V=Vd. Rectangular designs have a different
%   projection meaning and are deliberately not inferred by this API.
arguments
    basis (1,1) mdemat.data.function.Function
    nodes {mustBeNumeric,mustBeFinite}
    multiIndex (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative}
end
V=basis.eval(nodes).'; Vd=basis.diff(nodes,multiIndex).';
assert(size(V,1)==size(V,2),'mdemat:spm:CollocationShape', ...
    'Provide exactly one independent collocation point per mode.');
% A change in the units of one basis mode cannot change the rank of its
% sampled space. Apply the same column scaling to values and derivatives.
columnScale=max(max(abs(real(V)),[],1),max(abs(imag(V)),[],1));
assert(all(columnScale>0 & isfinite(columnScale)), ...
    'mdemat:spm:RankDeficient','Every mode needs finite sampled support.');
V=V./columnScale; Vd=Vd./columnScale;
[Q,R,P]=qr(V,0);
assert(all(abs(diag(R))>max(size(V))*eps(class(V))*norm(R,Inf)), ...
    'mdemat:spm:RankDeficient','Collocation nodes do not determine every mode.');
% V*P=Q*R, so D=(Vd*P/R)*Q'. Reuse the rank-certificate factorization;
% the conjugate transpose here comes from QR, not from basis synthesis.
if isvector(P), Vd=Vd(:,P); else, Vd=Vd*P; end
D=(Vd/R)*Q';
assert(all(isfinite(D),'all'),'mdemat:spm:DerivativeRange', ...
    'The collocation derivative is not representable.');
end
