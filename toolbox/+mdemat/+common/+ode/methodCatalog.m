function catalog=methodCatalog()
%METHODCATALOG Built-in ordinary differential method identities and orders.
names=["fe","emp","heun","ssprk2","ssprk3","exrk4","be","imp","sdirk2","sdirk3","sdirk4","esdirk3","bdf2","bdf3","ars111","ars222","ars443"];
classes=["Fe","Emp","Heun","Ssprk2","Ssprk3","Exrk4","Be","Imp","Sdirk2","Sdirk3","Sdirk4","Esdirk3","Bdf2","Bdf3","Ars111","Ars222","Ars443"]+"Integrator";
catalog=repmat(struct('Name',"",'ClassName',"",'Family',"",'Order',0,'OneStep',true),1,numel(names));
for k=1:numel(names)
    d=mdemat.common.ode.methodData(names(k));
    catalog(k)=struct('Name',d.Name,'ClassName',classes(k),'Family',d.Family,'Order',d.Order,'OneStep',d.Steps==1);
end
end
