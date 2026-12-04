classdef TestFiniteDifferenceMethods < matlab.unittest.TestCase
    methods (Test)
        function mixedDerivativeHasTheSparseAndAdjointActions(test)
            grid=mdemat.data.mesh.Grid({[0,.1,.4,.8,1],[0,.2,.6,1]});
            method=mdemat.common.fdm.DerivativeOperator(grid,[1,1],widths=4);
            [x,y]=ndgrid(grid.Vertices{:});u=x(:).^2.*y(:).^3;
            A=method.matrix();value=method.apply(u);
            test.verifyEqual(value,2*x(:).*3.*y(:).^2,AbsTol=3e-12);
            v=[u,1i*u];test.verifyEqual(method.apply(v),A*v,AbsTol=3e-12);
            test.verifyEqual(method.apply(v,operation="adjoint"),A'*v,AbsTol=3e-12);
            test.verifyEqual(method.apply(v,operation="transpose"),A.'*v,AbsTol=3e-12);
        end
        function actualSubclassStencilControlsBothSparseAndMatrixFree(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1,0,2],[5,4]);
            method=ScaledLaplacianProbe(grid);
            test.verifyFalse(method.IsPrepared);[x,y]=ndgrid(grid.Vertices{:});u=x(:).^2+3*y(:).^2;
            test.verifyEqual(method.apply(u),16*ones(numel(u),1),AbsTol=5e-12);
            test.verifyEqual(method.matrix()*u,method.apply(u),AbsTol=5e-12);
            test.verifyEqual(method.StencilCalls,2);
            method.matrix();method.apply(u);test.verifyEqual(method.StencilCalls,2);
            test.verifyEqual(method.algorithmIdentity().Parameters.Scale,2);
            method.reset();test.verifyFalse(method.IsPrepared);method.matrix();test.verifyEqual(method.StencilCalls,4);
        end
        function invalidPreparationAndMatrixNeverPublishACandidate(test)
            method=InvalidDerivativeProbe(mdemat.data.mesh.Grid.uniform([0,1],4));
            test.verifyError(@()method.prepare(),'mdemat:fdm:InvalidPlan');
            test.verifyFalse(method.IsPrepared);
            method.FailPreparation=false;method.prepare();test.verifyTrue(method.IsPrepared);
            test.verifyError(@()method.matrix(),'mdemat:fdm:Candidate');
            method.FailMatrix=false;A=method.matrix();
            test.verifyEqual(A*ones(5,1),zeros(5,1),AbsTol=1e-13);
        end
        function declaredVariantChangeInvalidatesPreparedMatrix(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],6);method=MutableLaplacianProbe(grid);
            first=method.matrix();method.Scale=2;second=method.matrix();
            test.verifyEqual(second,2*first,AbsTol=1e-13);
            x=grid.Vertices{1}(:);test.verifyEqual(method.apply(x.^2),4*ones(7,1),AbsTol=1e-12);
        end
        function ghostLiftUsesTheSameActualWeights(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],6);x=grid.Centroids{1}(:);
            lo=mdemat.common.fdm.ghostClosure(x,0,1,0,side="lower",ghostNodes=-1/12);
            hi=mdemat.common.fdm.ghostClosure(x,1,1,0,side="upper",ghostNodes=13/12);
            method=mdemat.common.fdm.DerivativeOperator(grid,2,location="cellcenter",axisClosures={{lo,hi}});
            data=reshape([0,1],1,2);value=method.apply(x.^2)+method.boundaryLift({data});
            test.verifyEqual(value,2*ones(6,1),AbsTol=5e-12);
            A=method.matrix();test.verifyEqual(method.apply(x,operation="adjoint"),A'*x,AbsTol=5e-12);
        end
    end
end
