classdef TestFdmTensor < matlab.unittest.TestCase
    methods (Test)
        function anisotropicTwoDimensionalPolynomialAndMixedTerms(test)
            grid=mdemat.data.mesh.Grid({[0,.1,.4,.7,1],[0,.3,.9,1.5]});
            plan=mdemat.common.fdm.derivativePlan(grid,[1,0;0,1;2,0;0,2;1,1],widths=[4,4]);
            [x,y]=ndgrid(grid.Vertices{:});x=x(:);y=y(:);u=x.^3.*y.^2;
            expected=[3*x.^2.*y.^2,2*x.^3.*y,6*x.*y.^2,2*x.^3,6*x.^2.*y];
            for k=1:5
                A=mdemat.common.fdm.derivativeMatrix(plan,term=k);
                action=mdemat.common.fdm.applyDerivative(plan,[u,2i*u],term=k);
                test.verifyEqual(action,[expected(:,k),2i*expected(:,k)],AbsTol=2e-12);
                test.verifyEqual(action,A*[u,2i*u],AbsTol=2e-12);
                v=exp(1i*x).*cos(y);
                test.verifyEqual(mdemat.common.fdm.applyDerivative(plan,v,term=k,operation="adjoint"),A'*v,AbsTol=2e-12);
            end
        end
        function threeDimensionalVectorCalculusAndSingletonAxis(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1,-1,2,0,2],[4,3,3]);
            plan=mdemat.common.fdm.derivativePlan(grid,[eye(3);2*eye(3)],widths=3);
            [x,y,z]=ndgrid(grid.Vertices{:});x=x(:);y=y(:);z=z(:);n=numel(x);
            u=x.^2+2*y.^2+3*z.^2;g=mdemat.common.fdm.gradient(plan,u);
            test.verifyEqual(g,[2*x,4*y,6*z],AbsTol=2e-13);
            test.verifyEqual(mdemat.common.fdm.laplacian(plan,u),12*ones(n,1),AbsTol=2e-12);
            V=[y,z,x];test.verifyEqual(mdemat.common.fdm.divergence(plan,V),zeros(n,1),AbsTol=1e-13);
            test.verifyEqual(mdemat.common.fdm.curl(plan,V),-ones(n,3),AbsTol=1e-13);
            singleton=mdemat.data.mesh.Grid.uniform([0,1,0,1],[1,4]);
            p=mdemat.common.fdm.derivativePlan(singleton,[0,1],location=["cellcenter","node"]);
            [x,y]=ndgrid(singleton.Centroids{1},singleton.Vertices{2});
            test.verifyEqual(mdemat.common.fdm.applyDerivative(p,y(:).^2),2*y(:),AbsTol=1e-13);
            test.verifyEqual(numel(x),5);
        end
        function periodicDirectSecondDerivativeRetainsCheckerboardMode(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],[12]);
            plan=mdemat.common.fdm.derivativePlan(grid,[1;2],periodic=true);
            checker=(-1).^(0:11)';D1=mdemat.common.fdm.derivativeMatrix(plan,term=1);
            D2=mdemat.common.fdm.derivativeMatrix(plan,term=2);
            test.verifyLessThan(norm(D1*checker,Inf),1e-12);
            test.verifyGreaterThan(norm(D2*checker,Inf),100);
            test.verifyGreaterThan(norm(D2-D1*D1,Inf),100);
        end
        function axisActionsRemainAvailableWhenGlobalSparseBudgetIsTooSmall(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1,0,1],[256,192]);
            plan=mdemat.common.fdm.derivativePlan(grid,[2,0;0,2],maxBytes=4*1024^2);
            [x,y]=ndgrid(grid.Vertices{:});u=x(:).^2+y(:).^2;
            test.verifyError(@() mdemat.common.fdm.derivativeMatrix(plan,term=1,maxBytes=4*1024^2), ...
                'mdemat:fdm:Capacity');
            actual=mdemat.common.fdm.applyDerivative(plan,u,term=1,maxBytes=4*1024^2);
            test.verifyEqual(actual,2*ones(size(u)),AbsTol=2e-9);
        end
        function matrixBudgetsAndLayoutAreChecked(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1,0,1],[8,9]);
            plan=mdemat.common.fdm.derivativePlan(grid,[2,0;0,2]);
            test.verifyError(@() mdemat.common.fdm.derivativeMatrix(plan,maxBytes=64),'mdemat:fdm:Capacity');
            test.verifyError(@() mdemat.common.fdm.applyDerivative(plan,ones(8,9)),'mdemat:fdm:Shape');
            test.verifyError(@() mdemat.common.fdm.derivativePlan(grid,[1,0],widths=100),'mdemat:fdm:StencilWidth');
        end
    end
end
