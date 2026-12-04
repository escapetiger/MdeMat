function batches=facetQuadrature(space,facetIds,options)
%FACETQUADRATURE Interior/boundary affine face batches with outward minus normals.
% Cells/LocalFaces are 2-by-nf; Coordinates d-by-nq-by-nf and Weights 1-by-nq-by-nf.
arguments
    space
    facetIds (1,:) double = 1:numel(space.Topology.Facets.IsBoundary)
    options.degree (1,1) double {mustBeInteger,mustBeNonnegative} = 2*space.Element.EmbeddedSuperdegree+2
end
f=space.Topology.Facets;
if any(~isfinite(facetIds))||any(facetIds~=fix(facetIds))||any(facetIds<1|facetIds>numel(f.IsBoundary))
    error('mdemat:fem:FacetSelection','Invalid facet IDs.');
end
mask=f.IsBoundary(facetIds);batches=struct('Interior',batch(find(~mask),true),'Boundary',batch(find(mask),false));
    function b=batch(pos,interior)
        ids=facetIds(pos);nf=numel(ids);d=space.NDims;X=[];W=[];N=[];rm=[];rp=[];
        for j=1:nf
            cellId=f.Cells(ids(j),1);lf=f.LocalFaces(ids(j),1);g=space.cellGeometry(cellId);ent=g.Entities{d}{lf};
            [xi,w,x,~,jac]=mdemat.common.fem.entityRule(ent,options.degree);
            nq=numel(w);n=ent.Normal;
            if dot(n,mean(ent.Vertices,2)-mean(g.Vertices,2))<0,n=-n;end
            X(:,:,j)=x;W(1,:,j)=w*jac;N(:,:,j)=repmat(n,1,nq);rm(:,:,j)=xi;
            if ~f.IsBoundary(ids(j))
                gp=space.cellGeometry(f.Cells(ids(j),2));rp(:,:,j)=gp.Jacobian\(x-gp.Origin);
            end
        end
        if nf==0
            if space.NDims==1,nq=1;
            else
                if space.NDims==2,kind="interval";elseif string(space.Element.CellType)=="tetrahedron",kind="triangle";else,kind="quadrilateral";end
                [~,wf]=mdemat.common.fem.referenceRule(kind,options.degree);nq=numel(wf);
            end
            X=zeros(space.NDims,nq,0);W=zeros(1,nq,0);N=X;rm=X;rp=X;
        end
        b=struct('Coordinates',X,'Weights',W,'Normals',N,'Cells',f.Cells(ids,:).', ...
            'LocalFaces',f.LocalFaces(ids,:).','ReferenceMinus',rm,'FacetIds',ids, ...
            'SelectionPositions',pos,'SpaceId',space.Identity);
        if interior,b.ReferencePlus=rp;end
    end
end
