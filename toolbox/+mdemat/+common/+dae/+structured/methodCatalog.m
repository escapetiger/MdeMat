function catalog=methodCatalog()
%METHODCATALOG Standard product-mass/augmented method identities only.
ordinary=mdemat.common.ode.methodCatalog();
catalog=repmat(struct('Name',"",'ClassName',"",'Order',NaN,'Family',"",'OneStep',true),1,numel(ordinary)+3);
for k=1:numel(ordinary)
    item=ordinary(k);family=item.Family;
    if family=="erk",family="explicit";elseif family=="dirk",family="implicit";elseif family=="bdf",family="multistep";end
    catalog(k)=struct('Name',item.Name,'ClassName',item.ClassName,'Order',item.Order,'Family',family,'OneStep',item.OneStep);
end
names=["exrk","dirk","imexrk"];classes=["ExrkIntegrator","DirkIntegrator","ImexrkIntegrator"];families=["explicit","implicit","imex"];
for j=1:3,catalog(numel(ordinary)+j)=struct('Name',names(j),'ClassName',classes(j),'Order',NaN,'Family',families(j),'OneStep',true);end
end
