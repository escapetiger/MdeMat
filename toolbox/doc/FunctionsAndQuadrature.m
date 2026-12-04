function result = FunctionsAndQuadrature()
%FUNCTIONSANDQUADRATURE Samples, modal moments and explicitly named measures.
%   R=FunctionsAndQuadrature() runs a bounded base-MATLAB example without
%   figures, files, RNG changes or optional symbolic dependencies.
%
%   Basis values B are modes-by-points. Nodal fit receives point samples;
%   modal fit receives moments int(conj(phi_j)*f). A Gram matrix is
%   conj(B)*diag(w)*B.'; its small physical scale must not be rounded to zero.
%   Coefficient solves preserve each trailing field axis after the first point or
%   equation axis. Tall nodal fits solve least squares using a scaled QR;
%   they are distinct from quadrature projection and do not form normal equations.
%
%   Standard-normal Hermite quadrature is a probability measure, not Lebesgue
%   measure on a finite interval. It cannot be reused as a composite spatial
%   rule. LogProbabilityWeights and WeightedBasis retain its high-order
%   contractions when raw probability weights underflow. Physical Maxwellian
%   functions and inner products belong to the physical spectral Hermite representation.
%
%   Polynomial/Fourier derivatives use their declared physical coordinates.
%   Spherical harmonic angles use mu=cos(theta), phi and surface dmu*dphi.
%   common.symbolic is an optional authoring/generation layer; numeric basis
%   evaluation does not start symbolic differentiation or load opaque handles.
%
%   See also mdemat.common.integrate.sampleToMoments,
%   mdemat.common.linalg.factorLeastSquares,
%   mdemat.common.integrate.GaussHermiteRule, mdemat.common.spm.hermiteSpace.
basis = mdemat.data.function.LegendreBasis(2);
rule = mdemat.common.integrate.GaussLegendreRule(1);
[points, weights] = rule.generate(mdemat.data.geometry.Orthotope([-1,1]),4);
values = basis.eval(points);
samples = (values(1,:)+2*values(2,:)-3*values(3,:)).';
modal = mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='modal');
modal.Mass=mdemat.common.integrate.weightedGram(modal.Basis.eval(reshape(points,size(points,1),[])),weights);modal.Design=modal.Mass;
moments = mdemat.common.integrate.sampleToMoments(samples,values,weights);
modalCoefficients = modal.solveMoments(moments);
nodal = mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='nodal');
nodal.Design=nodal.Basis.eval(reshape(points,size(points,1),[])).';
nodalCoefficients = nodal.solveFunctionals(samples);
gaussian = mdemat.common.integrate.GaussHermiteRule.standardData(6);
result = struct('ModalCoefficients',modalCoefficients, ...
    'NodalLeastSquaresCoefficients',nodalCoefficients, ...
    'Gram',modal.Mass,'ModalMoments',moments, ...
    'SampleResidual',norm(nodal.eval(points,nodalCoefficients).'-samples), ...
    'GaussianMass',sum(gaussian.ProbabilityWeights), ...
    'GaussianGram',gaussian.WeightedBasis*gaussian.WeightedBasis.', ...
    'Measures',{{'Lebesgue dx on [-1,1]','standard-normal probability'}});
end
