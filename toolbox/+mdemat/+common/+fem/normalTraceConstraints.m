function constraints=normalTraceConstraints(space,facets,flux,options)
%NORMALTRACECONSTRAINTS Prescribe outward normal flux using canonical facet moments.
arguments
    space
    facets (1,:) double
    flux = 0
    options.tolerance (1,1) double {mustBePositive} = 1e-10
end
if space.Conformity~="Hdiv",error('mdemat:fem:ConstraintConformity','Normal trace constraints require Hdiv.');end
mdemat.common.fem.internal.boundaryDofs(space,facets);f=space.Topology.Facets;B=sparse(0,space.NGlobalDofs);data=[];
for fid=facets
    e=f.Cells(fid,1);lf=f.LocalFaces(fid,1);g=space.cellGeometry(e);ent=g.Entities{space.NDims}{lf};n=ent.Normal;
    if dot(n,mean(ent.Vertices,2)-mean(g.Vertices,2))<0,n=-n;end
    ds=space.Element.Recipe.Dofs;local=find([ds.EntityDimension]==space.NDims-1&[ds.EntityIndex]==lf);
    val=space.Element.applyDofs(g,@(X) normalField(X,n,flux),dofs=local);
    ix=space.dofIndices(e);nr=numel(local);rows=sparse(1:nr,ix(local),ones(1,nr),nr,space.NGlobalDofs);B=[B;rows];
    data=[data;val];
end
if isempty(data),data=zeros(0,1);end
constraints=mdemat.common.fem.internal.makeConstraints(space,B,data,options.tolerance);
end
function V=normalField(X,n,flux)
F=mdemat.common.fem.internal.sourceValues(flux,X,1);V=reshape(n,[],1,1,1).*F;
end
