function integrator=createIntegrator(name,options)
%CREATEINTEGRATOR Construct a built-in ordinary method, never select stages.
% Research algorithms are passed directly as actual concrete subclass objects.
arguments
    name (1,1) string
    options.tableau (1,1) struct = struct()
end
data=mdemat.common.ode.methodData(name,tableau=options.tableau);
catalog=mdemat.common.ode.methodCatalog();index=find([catalog.Name]==data.Name,1);
if isempty(index)
    switch data.Family
        case "erk",integrator=mdemat.common.ode.ExrkIntegrator(data);
        case "dirk",integrator=mdemat.common.ode.DirkIntegrator(data);
        case "imex",integrator=mdemat.common.ode.ImexrkIntegrator(data);
        otherwise,error('mdemat:ode:UnknownMethod','Unknown ordinary method.');
    end
else
    constructor=str2func("mdemat.common.ode."+catalog(index).ClassName);integrator=constructor();
end
end
