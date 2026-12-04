function result=RepresentationMethods()
%REPRESENTATIONMETHODS Concrete quadrature/filter methods and owned projection.
%   Silent, bounded examples return numerical values without files/figures.
%   A method subclass customizes protected canonical/row/combination stages;
%   the actual object is retained by copy and explicit prototype restoration.
%   Modal filter subclasses implement logExponentScale(logPower,dt), where
%   logPower=Gamma*log((mode-1)/count). Return log(s), not the complete
%   damping exponent Beta*p*s. TC/quasi keep dt=0 identity; Hou-Li is per-step.

rule=mdemat.common.integrate.GaussLegendreRule(1);
domain=mdemat.data.geometry.Orthotope([0,1]);
method=mdemat.common.integrate.RichardsonIntegrator(rule,nLevels=3,errorPowers=[2,4]);
method.setPoints(domain,1);
integral=method.integrate(@(x)x.^4);
record=mdemat.common.integrate.describeRepresentation(method);
restored=mdemat.common.integrate.restoreRepresentation(record);

samples=mdemat.common.integrate.Integrator(rule);samples.setPoints(domain,3);
space=mdemat.common.spm.SpectralSpace(mdemat.data.function.LegendreBasis(2),domain,rule.measureInfo(),samples);
nodes=space.Projection.Nodes;coefficients=space.projectSamples((1+nodes.^2).');
% Projection returns a detached workspace. Change the functional explicitly.
view=space.Projection;view.Weights=2*view.Weights;space.setProjection(view);
projected=space.projectSamples((1+nodes.^2).');
filter=mdemat.common.spm.TimeConsistentFilter(beta=2,gamma=2,cutoff=.25);
result=struct('Richardson',integral,'RestoredRichardson',restored.integrate(@(x)x.^4), ...
    'Coefficients',coefficients,'UpdatedCoefficients',projected,'FilterWeights',filter.weights(4,.1));

% For a custom concrete method record, pass its trusted configured prototype:
% record=mdemat.common.integrate.describeRepresentation(myMethod);
% resumed=mdemat.common.integrate.restoreRepresentation(record,prototype=myMethod);
% No saved class name is executed. A changed class/version/configuration fails.
% spm.restoreSpace(record,prototype=mySpectralSpace) follows the same contract.
% Hermite ratios retain the separate Projection.projectRatio input semantics.
end
