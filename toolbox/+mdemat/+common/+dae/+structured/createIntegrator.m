function integrator = createIntegrator(name, horizon, options)
%CREATEINTEGRATOR Construct only an explicitly registered numerical method.
%   createIntegrator("exrk4",final) and createIntegrator("Exrk4Integrator",final)
%   are equivalent. HORIZON is a final time or [initial,final]. Generic RK
%   families require nStages and a caller-supplied tableau; split methods
%   require factors. No name from a saved record is executed without lookup.
arguments
    name (1, 1) string
    horizon (1, :) double {mustBeReal, mustBeFinite}
    options.nStages (1, 1) double {mustBeInteger, mustBePositive, mustBeFinite} = 1
    options.factors = {}
    options.linOpts (1, 1) struct = struct()
end
catalog = mdemat.common.dae.structured.methodCatalog();
name = erase(erase(erase(name, "mdemat.common.dae.structured."),"mdemat.common.dae."),"mdemat.common.ode.");
selected = find(strcmpi(name, [catalog.Name]) | strcmpi(name, [catalog.ClassName]), 1);
if isempty(selected)
    error('mdemat:ode:UnknownMethod', 'Unknown built-in ODE method: %s.', name);
end
entry = catalog(selected);
switch entry.ClassName
    case "ExrkIntegrator"
        integrator = mdemat.common.dae.structured.ExrkIntegrator(options.nStages, horizon);
    case "DirkIntegrator"
        integrator = mdemat.common.dae.structured.DirkIntegrator(options.nStages, horizon);
    case "ImexrkIntegrator"
        integrator = mdemat.common.dae.structured.ImexrkIntegrator(options.nStages, horizon);
    otherwise
        factory = str2func("mdemat.common.dae.structured."+entry.ClassName);
        integrator = factory(horizon);
end
if ~isempty(fieldnames(options.linOpts)), integrator.reset(linOpts=options.linOpts); end
end
