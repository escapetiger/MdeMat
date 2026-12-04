function [alpha,beta]=bdfCoefficients(step,accepted,order)
%BDFCOEFFICIENTS Reuse the pure ordinary time-discretization coefficients.
[alpha,beta]=mdemat.common.ode.bdfCoefficients(step,accepted,order);
end
