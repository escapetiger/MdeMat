function sigma = filterWeights(count, dt, options)
%HERMITEFILTER Numerical high-mode damping, separate from physical collisions.
%   Modes are one-based; normalized mode index eta=(mode-1)/count sets the cutoff.
%   Above cutoff, sigma=exp(-beta*eta^gamma*g). Hou-Li uses g=1,
%   tc uses g=timeScale*dt, and quasi-tc uses g=(timeScale*dt)^(1-eta^gamma).
%   Only tc is an exact damping semigroup under time subdivision. The
%   quasi-tc policy follows equations (30)-(31) of arXiv:1712.06433v2;
%   it has a unit small-step limit at each retained eta<1 but is not a
%   fixed-generator continuous-time model. APDGHS retains timeScale=epsilon.
arguments
    count (1,1) double {mustBeFinite,mustBeInteger,mustBePositive}
    dt (1,1) double {mustBeFinite,mustBeNonnegative}
    options.modes double {mustBeFinite,mustBeInteger,mustBePositive} = 1:count
    options.type {mustBeMember(options.type,{'hou-li','tc','quasi-tc'})} = 'hou-li'
    options.timeScale (1,1) double {mustBeFinite,mustBePositive} = 1
    options.beta (1,1) double {mustBeFinite,mustBePositive} = 36
    options.gamma (1,1) double {mustBeFinite,mustBePositive} = 36
    options.cutoff (1,1) double {mustBeFinite,mustBePositive} = 2/3
end
filter=mdemat.common.spm.createModalFilter(string(options.type), ...
    beta=options.beta,gamma=options.gamma,cutoff=options.cutoff,timeScale=options.timeScale);
sigma=filter.weights(count,dt,modes=options.modes);
end
