classdef TestFdmBoundary < matlab.unittest.TestCase
    methods (Test)
        function dirichletEliminationPreservesHermitianAndNonzeroLift(test)
            A=sparse([4,-1,0;-1,4,-1;0,-1,4]);b=[1,2;3,4;5,6];
            c=struct('Version',1,'Matrix',sparse([1,2],[1,3],1,2,3),'Values',[2,4;3,5], ...
                'RowIds',[1;3],'IsDirichlet',true(2,1),'FixedIndices',[1;3],'FixedValues',[2,4;3,5]);
            [R,r,recovery]=mdemat.common.fdm.applyBoundary(A,b,c);
            test.verifyEqual(full(R),4);test.verifyEqual(r,[8,13]);test.verifyEqual(recovery.FreeIndices,2);
            op=struct('Size',[3,3],'Apply',@(u)A*u,'Adjoint',@(u)A'*u);
            [M,m]=mdemat.common.fdm.applyBoundary(op,b,c);
            test.verifyEqual(full(M.Apply([2,3])),full(R*[2,3]));test.verifyEqual(full(M.Adjoint([2,3])),full(R'*[2,3]));test.verifyEqual(m,r);
        end
        function robinRowsUseOutwardNormalsAndExplicitCornerPolicies(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],[5]);p=mdemat.common.fdm.derivativePlan(grid,2,boundaryWidths=4);
            specs=[face(1,"lower",2,3,2),face(1,"upper",2,3,8)];
            c=mdemat.common.fdm.boundaryRows(p,specs);x=grid.Vertices{1}(:);u=1+x.^2;
            test.verifyEqual(c.Matrix*u,[2;10],AbsTol=1e-13);
            test.verifyError(@() mdemat.common.fdm.boundaryRows(p,face(1,"lower",realmin,0,realmax)), ...
                'mdemat:fdm:UnrepresentableBoundary');
            grid=mdemat.data.mesh.Grid.uniform([0,1,0,1],[3,3]);p=mdemat.common.fdm.derivativePlan(grid,2*eye(2));
            specs=[face(1,"lower",1,0,0),face(2,"lower",1,0,0)];
            c=mdemat.common.fdm.boundaryRows(p,specs);test.verifyEqual(numel(c.RowIds),7);
            specs(2).Values=1;
            test.verifyError(@() mdemat.common.fdm.boundaryRows(p,specs),'mdemat:fdm:BoundaryConflict');
            specs=[face(1,"lower",0,1,0),face(2,"lower",0,1,0)];
            test.verifyError(@() mdemat.common.fdm.boundaryRows(p,specs),'mdemat:fdm:BoundaryConflict');
            c=mdemat.common.fdm.boundaryRows(p,specs,faceMasks={true(4,1),[false;true;true;true]});
            test.verifyEqual(numel(c.RowIds),7);
        end
        function replacementAdjointHasBoundaryRowContribution(test)
            A=sparse([3,1,0;2,4,1;0,-1,2])+1i*speye(3);
            c=struct('Version',1,'Matrix',sparse([1,2,0]),'Values',2,'RowIds',1, ...
                'IsDirichlet',false,'FixedIndices',zeros(0,1),'FixedValues',zeros(0,1));
            op=struct('Size',[3,3],'Apply',@(u)A*u,'Adjoint',@(v)A'*v);
            [R,b]=mdemat.common.fdm.applyBoundary(A,ones(3,1),c,method="replaceRows");
            [M,m]=mdemat.common.fdm.applyBoundary(op,ones(3,1),c,method="replaceRows");
            u=[1;2i;3];test.verifyEqual(M.Apply(u),R*u);test.verifyEqual(M.Adjoint(u),R'*u);test.verifyEqual(m,b);
        end
        function ghostPolynomialNormalScaleAndFullSourceOrdering(test)
            x=(.5:1:5.5)';ghost=[-.5;-1.5];
            lower=mdemat.common.fdm.ghostClosure(x,0,2,3,side="lower",ghostNodes=ghost,polynomialDegree=4);
            u=@(z) 1+2*z-3*z.^2+.2*z.^3+.1*z.^4;
            full=lower.Eext*u(x)+lower.Bext*(2-6);
            test.verifyEqual(full,u(lower.SourceNodes),AbsTol=2e-11);
            test.verifyEqual(lower.SourceNodes(lower.PhysicalRowIds),x);
            test.verifyEqual(lower.Eext(lower.PhysicalRowIds,:),speye(numel(x)));
            test.verifyError(@() mdemat.common.fdm.ghostClosure(x,0,realmin,realmax, ...
                side="lower",ghostNodes=ghost,polynomialDegree=4),'mdemat:fdm:UnrepresentableClosure');
            upper=mdemat.common.fdm.ghostClosure(x,6,2,3,side="upper",ghostNodes=6.5,polynomialDegree=4);
            d=@(z) 2-6*z+.6*z.^2+.4*z.^3;
            test.verifyEqual(upper.Eext*u(x)+upper.Bext*(2*u(6)+3*d(6)),u(upper.SourceNodes),AbsTol=2e-10);
            test.verifyError(@() mdemat.common.fdm.ghostClosure(x,0,1,0,side="lower",ghostNodes=.25), ...
                'mdemat:fdm:InvalidClosure');
        end
        function twoSidedGhostMergeAndAffineLift(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],[8]);x=grid.Centroids{1}(:);h=1/8;
            lo=mdemat.common.fdm.ghostClosure(x,0,1,0,side="lower",ghostNodes=-h/2,polynomialDegree=3);
            hi=mdemat.common.fdm.ghostClosure(x,1,1,0,side="upper",ghostNodes=1+h/2,polynomialDegree=3);
            p=mdemat.common.fdm.derivativePlan(grid,2,location="cellcenter",axisClosures={{lo,hi}});
            E=p.AxisExtensions{1};test.verifySize(E.Eext,[10,8]);test.verifySize(E.Bext,[10,2]);
            values=x.^3+2;g=[2,3];
            result=mdemat.common.fdm.applyDerivative(p,values)+mdemat.common.fdm.boundaryLift(p,g);
            test.verifyEqual(result,6*x,AbsTol=3e-12);
            A=mdemat.common.fdm.derivativeMatrix(p);v=sin(x)+1i;
            test.verifyEqual(mdemat.common.fdm.applyDerivative(p,v,operation="adjoint"),A'*v,AbsTol=1e-12);
            test.verifyError(@() mdemat.common.fdm.derivativePlan( ...
                mdemat.data.mesh.Grid.uniform([0,1,0,1],[8,8]),[1,1],location="cellcenter",axisClosures={{lo,hi},[]}), ...
                'mdemat:fdm:GhostMixedDerivative');
        end
        function trueLeftNullspaceAndMultipleGaugeConditions(test)
            % Non-symmetric singular system: left nullspace is not ones.
            A=sparse([1,-1;2,-2]);zl=[-2;1];zr=ones(2,1);gauge=[1,0];
            c=struct('Version',1,'Matrix',sparse(0,2),'Values',zeros(0,1),'RowIds',zeros(0,1), ...
                'IsDirichlet',false(0,1),'FixedIndices',zeros(0,1),'FixedValues',zeros(0,1));
            [~,b]=mdemat.common.fdm.applyBoundary(A,[1;2],c,method="replaceRows",leftNullspace=zl,rightNullspace=zr,gauge=gauge);
            test.verifyEqual(b,[1;2]);
            test.verifyError(@() mdemat.common.fdm.applyBoundary(A,[1;-1],c,method="replaceRows", ...
                leftNullspace=zl,rightNullspace=zr,gauge=gauge),'mdemat:fdm:IncompatibleForcing');
            test.verifyError(@() mdemat.common.fdm.applyBoundary(A,[1;2],c,method="replaceRows", ...
                leftNullspace=zl,rightNullspace=zr,gauge=[1,-1]),'mdemat:fdm:Gauge');
            A=sparse(2,2);zl=eye(2);zr=eye(2);
            [~,b]=mdemat.common.fdm.applyBoundary(A,zeros(2,1),c,method="replaceRows",leftNullspace=zl,rightNullspace=zr,gauge=eye(2));
            test.verifyEqual(b,zeros(2,1));
        end
    end
end
function s=face(axis,side,alpha,beta,values)
s=struct('Axis',axis,'Side',side,'Alpha',alpha,'Beta',beta,'Values',values);
end
