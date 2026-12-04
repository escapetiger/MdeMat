function [derivative,targetSpace]=differentiateCoefficients(space,coefficients,multiIndex)
%DIFFERENTIATECOEFFICIENTS Return coefficients and their actual target space.
arguments
    space (1,1) mdemat.common.spm.SpectralSpace
    coefficients {mustBeNumeric,mustBeFinite}
    multiIndex (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative}
end
[derivative,targetSpace]=space.differentiateCoefficients(coefficients,multiIndex);
end
