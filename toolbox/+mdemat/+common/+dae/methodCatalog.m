function catalog=methodCatalog()
%METHODCATALOG Existing supported residual methods, not product workspaces.
names=["be","sdirk2","sdirk3","sdirk4","bdf2","bdf3"];
classes=["Be","Sdirk2","Sdirk3","Sdirk4","Bdf2","Bdf3"]+"Integrator";
catalog=repmat(struct('Name',"",'ClassName',"",'Order',0),1,numel(names));
for k=1:numel(names)
    value=mdemat.common.ode.methodData(names(k));catalog(k)=struct('Name',names(k),'ClassName',classes(k),'Order',value.Order);
end
end
