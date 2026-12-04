function integrator=createIntegrator(name,options)
%CREATEINTEGRATOR Safe construction of an existing residual method only.
arguments
    name (1,1) string
    options.tableau (1,1) struct = struct()
end
value=mdemat.common.ode.methodData(name,tableau=options.tableau);catalog=mdemat.common.dae.methodCatalog();
index=find([catalog.Name]==value.Name,1);
if isempty(index)
    if value.Family~="dirk"||any(diag(value.A)<=0)||value.c(end)~=1||~isequal(value.b,value.A(end,:))
        error('mdemat:dae:UnsupportedMethod','Residual DAEs require BDF or a stiffly accurate positive-diagonal DIRK.');
    end
    integrator=mdemat.common.dae.DirkIntegrator(value);
else,constructor=str2func("mdemat.common.dae."+catalog(index).ClassName);integrator=constructor();end
end
