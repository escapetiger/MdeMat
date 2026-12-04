function integrator=createIntegrator(name,horizon,options)
%CREATEINTEGRATOR Construct only the selected real composition, not its leaves.
arguments
    name (1,1) string
    horizon (1,:) double {mustBeReal,mustBeFinite}
    options.factors cell
    options.linOpts (1,1) struct = struct()
end
name=lower(erase(erase(name,"mdemat.common.splitting."),"Integrator"));
switch name
    case {"lie_trotter","lietrotter"},integrator=mdemat.common.splitting.LieTrotterIntegrator(factors=options.factors);
    case "strang",integrator=mdemat.common.splitting.StrangIntegrator(factors=options.factors);
    otherwise,error('mdemat:ode:UnknownMethod','Unknown composition.');
end
if isscalar(horizon),requested=mdemat.common.execution.timeData(horizon);
elseif numel(horizon)==2,requested=mdemat.common.execution.timeData(horizon(2),initial=horizon(1));
else,error('mdemat:ode:TimeInterval','Use a scalar final time or [initial,final].');end
if integrator.Time.Initial~=requested.Initial||integrator.Time.Final~=requested.Final
    error('mdemat:ode:FactorClockMismatch','Composition and requested horizons differ.');
end
if ~isempty(fieldnames(options.linOpts)),integrator.reset(linOpts=options.linOpts);end
end
