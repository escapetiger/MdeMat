function coefficients=project(space,samples)
%PROJECT Solve the declared quadrature pairing against sample moments.
%   A positive nondegenerate pairing defines an orthogonal projection;
%   signed quadrature weights alone do not establish an inner product.
%   Rows are integration points; trailing axes are independent fields.
%   Hermite ratio data must use Projection.projectRatio explicitly: dividing
%   underflowed physical samples by a Maxwellian is never performed here.
arguments
    space (1,1) mdemat.common.spm.SpectralSpace
    samples {mustBeNumeric,mustBeFinite}
end
coefficients=space.projectSamples(samples);
end
