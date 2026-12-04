classdef TestFdmGhostConvergence < matlab.unittest.TestCase
    methods (Test)
        function nodalAndCellcenterGhostLocalAccuracy(test)
            for location=["node","cellcenter"]
                errors=zeros(1,3);sizes=[12,24,48];
                for k=1:numel(sizes)
                    n=sizes(k);grid=mdemat.data.mesh.Grid.uniform([0,1],n);h=1/n;
                    if location=="node",x=grid.Vertices{1}(:);glo=-h;ghi=1+h;
                    else,x=grid.Centroids{1}(:);glo=-h/2;ghi=1+h/2;end
                    % p=3 gives O(h^2) local second derivatives, including
                    % the first/last physical rows after Robin extension.
                    lo=mdemat.common.fdm.ghostClosure(x,0,1,1,side="lower",ghostNodes=glo,polynomialDegree=3);
                    hi=mdemat.common.fdm.ghostClosure(x,1,1,1,side="upper",ghostNodes=ghi,polynomialDegree=3);
                    p=mdemat.common.fdm.derivativePlan(grid,2,location=location,axisClosures={{lo,hi}});
                    result=mdemat.common.fdm.applyDerivative(p,exp(x))+ ...
                        mdemat.common.fdm.boundaryLift(p,[0,2*exp(1)]);
                    errors(k)=norm(result-exp(x),Inf);
                end
                rates=log2(errors(1:2)./errors(2:3));test.verifyGreaterThan(rates,[1.8,1.8]);
            end
        end
        function multidimensionalFaceLoadsHaveCorrectTangentialOrdering(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1,-1,2],[8,6]);x=grid.Centroids{1}(:);y=grid.Vertices{2}(:);h=1/8;
            lo=mdemat.common.fdm.ghostClosure(x,0,1,0,side="lower",ghostNodes=-h/2,polynomialDegree=3);
            hi=mdemat.common.fdm.ghostClosure(x,1,1,0,side="upper",ghostNodes=1+h/2,polynomialDegree=3);
            p=mdemat.common.fdm.derivativePlan(grid,[2,0;0,2],location=["cellcenter","node"], ...
                axisClosures={{lo,hi},[]});
            [X,Y]=ndgrid(x,y);u=X.^3.*(1+Y.^2)+2;
            data=[2*ones(size(y)),3+y.^2];
            result=mdemat.common.fdm.applyDerivative(p,u(:),term=1)+mdemat.common.fdm.boundaryLift(p,data,term=1);
            test.verifyEqual(result,6*X(:).*(1+Y(:).^2),AbsTol=8e-12);
            U=[u(:),2i*u(:)];G=cat(3,data,2i*data);
            expected=[6*X(:).*(1+Y(:).^2),12i*X(:).*(1+Y(:).^2)];
            test.verifyEqual(mdemat.common.fdm.applyDerivative(p,U,term=1)+mdemat.common.fdm.boundaryLift(p,G,term=1),expected,AbsTol=2e-11);
        end
    end
end
