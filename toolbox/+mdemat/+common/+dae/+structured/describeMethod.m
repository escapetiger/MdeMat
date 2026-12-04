function [data,identity]=describeMethod(workspace)
%DESCRIBEMETHOD Actual coefficient data and exact identity, not executable behavior.
if ~isa(workspace,'mdemat.common.dae.structured.ConstrainedIntegrator')
    error('mdemat:dae:MethodDescription','Describe one actual structured method.');
end
identity=workspace.methodIdentity();catalog=mdemat.common.dae.structured.methodCatalog();
name=erase(string(class(workspace)),"mdemat.common.dae.structured.");selected=find([catalog.ClassName]==name,1);
if isa(workspace,'mdemat.common.dae.structured.BdfIntegrator')
    data=mdemat.common.ode.methodData("bdf"+workspace.NSteps);if isempty(selected),data.Order=NaN;end
    return;
end
if isa(workspace,'mdemat.common.dae.structured.ImexrkIntegrator'),family="imexrk";
elseif isa(workspace,'mdemat.common.dae.structured.DirkIntegrator'),family="dirk";
elseif isa(workspace,'mdemat.common.dae.structured.ExrkIntegrator'),family="exrk";
elseif isa(workspace,'mdemat.common.dae.structured.FeIntegrator')
    data=mdemat.common.ode.methodData("fe");if isempty(selected),data.Order=NaN;end;return;
elseif isa(workspace,'mdemat.common.dae.structured.BeIntegrator')
    data=mdemat.common.ode.methodData("be");if isempty(selected),data.Order=NaN;end;return;
else,error('mdemat:dae:MethodDescription','A specialized method must describe its own numerical data.');end
tableau=struct('Order',NaN);
for field=["A","b","c","AI","AE","bI","bE"],if isprop(workspace,field),tableau.(field)=workspace.(field);end,end
data=mdemat.common.ode.methodData(family,tableau=tableau);
if ~isempty(selected)&&isfinite(catalog(selected).Order)
    standard=mdemat.common.ode.methodData(catalog(selected).Name);actual=data;actual.Name=standard.Name;actual.Order=standard.Order;
    if isequaln(actual,standard),data=actual;end
end
end
