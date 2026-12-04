function matrix = weightedGram(basis,weights)
%WEIGHTEDGRAM G_ij=sum_q w_q*conj(phi_i(x_q))*phi_j(x_q).
% Real signed quadrature weights are retained without pruning or assuming SPD.
arguments
    basis (:,:) {mustBeNumeric,mustBeFinite}
    weights {mustBeNumeric,mustBeReal,mustBeFinite}
end
if ~isvector(weights)||size(basis,2)~=numel(weights)
    error('mdemat:integrate:SampleShape','Basis columns must match quadrature weights.');
end
matrix=(conj(basis).*reshape(weights,1,[]))*basis.';
end
