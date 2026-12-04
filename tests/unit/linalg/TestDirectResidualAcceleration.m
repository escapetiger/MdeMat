classdef TestDirectResidualAcceleration < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixture(test)
            folder=fullfile(fileparts(fileparts(mfilename('fullpath'))),'fixtures','methods');
            test.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
        end
    end
    methods (Test)
        function matrixNormFollowsItsFactorizationOwner(test)
            A=[4,1;1,3];method=DirectResidualProbe(tol=1e-12);
            method.setLhs(A);method.precompute();
            test.verifyEqual(method.Decomp.logNormA,log(norm(A,1)),AbsTol=2e-15);
            first=method.solve(b=[1;2]);second=method.solve(b=[3;4]);
            test.verifyEqual(first,A\[1;2],AbsTol=2e-15);test.verifyEqual(second,A\[3;4],AbsTol=2e-15);
            test.verifyEqual([method.Factors,method.Applies],[1,2]);
            before=method.captureWorkspace();
            method.solve(A=2*A,b=[3;4]);
            test.verifyEqual(method.Decomp.logNormA,log(norm(2*A,1)),AbsTol=2e-15);
            method.restoreWorkspace(before);
            test.verifyEqual(method.Decomp.logNormA,before.Values.Decomp.logNormA);
            test.verifyEqual(method.solve(b=[5;6]),A\[5;6],AbsTol=2e-15);
            method.setLhs(sparse(A));method.precompute();
            test.verifyEqual(method.Decomp.logNormA,log(norm(A,1)),AbsTol=2e-15);
        end

        function boundedMultiRhsKeepsIndependentTrueResiduals(test)
            n=37;columns=19;A=spdiags([-ones(n,1),4*ones(n,1),-ones(n,1)],-1:1,n,n);
            B=sin((1:n).'+(1:columns)/7)+1i*cos((1:n).'/3+(1:columns));
            operators={A,full(A)};
            for storage=1:numel(operators)
                A=operators{storage};
                method=DirectResidualProbe(tol=1e-12,maxBytes=64*n*3);
                method.Offset=1e-4*mod(1:columns,2);
                [X,r]=method.solve(A=A,b=B,failOnFailure=false);
                test.verifyEqual([method.Factors,method.Applies],[1,1]);
                test.verifyNumElements(r.rhsReports,columns);
                for column=1:columns
                    residual=B(:,column)-A*X(:,column);
                    expected=norm(residual,2)/norm(B(:,column),2);
                    backward=norm(residual,1)/(norm(A,1)*norm(X(:,column),1)+norm(B(:,column),1));
                    test.verifyEqual(r.rhsReports(column).relativeResidual,expected,AbsTol=2e-15);
                    test.verifyEqual(r.rhsReports(column).trueResidualNorm,norm(residual,2),AbsTol=2e-15);
                    test.verifyEqual(r.rhsReports(column).backwardResidual,backward,AbsTol=2e-15);
                    test.verifyEqual(r.rhsReports(column).converged,mod(column,2)==0);
                end
                test.verifyFalse(r.converged);
                test.verifyEqual(r.relativeResidual,max([r.rhsReports.relativeResidual]));
                test.verifyEqual(r.backwardResidual,max([r.rhsReports.backwardResidual]));
            end
        end

        function sparseRhsUsesItsIndependentColumnResiduals(test)
            A=[4,1,0;1,3,1;0,1,2];B=sparse([1,0,2;0,3,0;4,0,5]);
            method=mdemat.common.linalg.DirectSolver(tol=1e-12,maxBytes=64*3);
            [X,r]=method.solve(A=A,b=B);
            test.verifyEqual(full(X),A\full(B),AbsTol=3e-15);
            test.verifyTrue(r.converged);
            for column=1:size(B,2)
                residual=B(:,column)-A*X(:,column);
                test.verifyEqual(r.rhsReports(column).trueResidualNorm,norm(residual,2));
            end
        end

        function explicitDerivedPreparationMayOmitTheNormCache(test)
            method=DirectResidualProbe(tol=1e-12);method.OmitNormCache=true;
            A=[3,1;1,2];B=[1,3;2,4];[X,r]=method.solve(A=A,b=B);
            test.verifyFalse(isfield(method.Decomp,'logNormA'));test.verifyTrue(r.converged);
            test.verifyEqual(X,A\B,AbsTol=3e-15);
            test.verifyEqual([method.Factors,method.Applies],[1,1]);
        end

        function zeroToleranceRetainsPerColumnMultiplication(test)
            A=[4,1,0;1,3,1;0,1,2];B=reshape(sin(1:12),3,4);
            method=mdemat.common.linalg.DirectSolver(tol=0,absoluteTolerance=0);
            [X,r]=method.solve(A=A,b=B,failOnFailure=false);
            for column=1:size(B,2)
                residual=B(:,column)-A*X(:,column);
                test.verifyEqual(r.rhsReports(column).trueResidualNorm,norm(residual,2));
                test.verifyEqual(r.rhsReports(column).converged,all(residual==0));
            end
        end

        function extremeAndSubnormalColumnsKeepScaledAcceptance(test)
            large=complex(1.3e308,1.3e308);B=[large,large;large,-large];
            method=DirectResidualProbe(tol=1e-12);method.Offset=1e292;
            [X,r]=method.solve(A=eye(2),b=B);
            test.verifyTrue(r.converged);
            for column=1:2
                residual=B(:,column)-X(:,column);
                expected=norm(residual/1.3e308,2)/norm(B(:,column)/1.3e308,2);
                test.verifyEqual(r.rhsReports(column).relativeResidual,expected,AbsTol=3e-30);
                test.verifyTrue(isfinite(r.rhsReports(column).backwardResidual));
            end
            tiny=realmin*eps*[1,2;3,4];
            exact=mdemat.common.linalg.DirectSolver(tol=0,absoluteTolerance=0);
            [X,r]=exact.solve(A=eye(2),b=tiny);
            test.verifyEqual(X,tiny);test.verifyTrue(r.converged);
            test.verifyEqual([r.rhsReports.trueResidualNorm],[0,0]);
        end
    end
end
