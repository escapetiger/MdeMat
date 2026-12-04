function I = gaussianHermiteMoments(m, mu, sigma)
%GAUSSIANHERMITEMOMENTS Expectations E[He_k(X)/sqrt(k!)] for X~N(mu,sigma^2).
%
% m     : scalar maximum polynomial order; output covers 0:m
% mu    : mean of Gaussian
% sigma : standard deviation

arguments
    m (1, 1) double {mustBeFinite, mustBeInteger, mustBeNonnegative}
    mu (1, 1) double {mustBeFinite, mustBeReal}
    sigma (1, 1) double {mustBeFinite, mustBeReal, mustBeNonnegative}
end


I = zeros(1, m+1);

I(1) = 1;

if m < 1, return; end

I(2) = mu;

if m < 2, return; end

for k = 2:m
    I(k+1) = (mu * I(k) + (sigma^2 - 1) * sqrt(k-1) * I(k-1)) / sqrt(k);
end

end
