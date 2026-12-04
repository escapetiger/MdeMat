function space=hermiteSpace(nDims,order,options)
%HERMITESPACE Physical Maxwell-Hermite modes and fused M_T^-1 projection.
arguments
    nDims (1,1) double {mustBeFinite,mustBeInteger,mustBePositive}
    order (1,1) double {mustBeFinite,mustBeInteger,mustBePositive}
    options.temperature (1,1) double {mustBeFinite,mustBeReal,mustBePositive}=1
end
basis=mdemat.data.function.MaxwellHermiteBasis(nDims,order,options.temperature);
projection=mdemat.common.spm.HermiteProjection(nDims,order,options.temperature);
domain=mdemat.data.geometry.Orthotope(repmat([-Inf,Inf],1,nDims));
measure=struct('Kind','inverse-Maxwellian','Temperature',options.temperature);
space=mdemat.common.spm.SpectralSpace(basis,domain,measure,projection,mass=eye(basis.NCodims));
end
