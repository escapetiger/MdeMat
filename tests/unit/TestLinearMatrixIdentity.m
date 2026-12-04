classdef TestLinearMatrixIdentity < matlab.unittest.TestCase
    methods (Test)
        function fullAndSparseBindingsHaveIndependentFactors(test)
            matrix=[4,1;1,3];
            solver=preparedSolver(matrix,1e-12);
            assertRebound(test,solver,sparse(matrix));
            [value,statistics]=solver.solve();
            test.verifyEqual(full(value),[1;7]/11,'AbsTol',3e-15);
            test.verifyTrue(statistics.converged);
            assertRebound(test,solver,matrix);
            test.verifyEqual(solver.solve(),[1;7]/11,'AbsTol',3e-15);
        end

        function singleAndDoubleBindingsKeepRequestedPrecision(test)
            matrix=[4,1;1,3];
            solver=preparedSolver(matrix,1e-5);
            assertRebound(test,solver,single(matrix));
            solver.setRhs(single([1;2]));
            [value,statistics]=solver.solve();
            test.verifyClass(value,'single');
            test.verifyEqual(double(value),[1;7]/11,'AbsTol',2e-7);
            test.verifyTrue(statistics.converged);
            assertRebound(test,solver,matrix);
            solver.setRhs([1;2]);
            value=solver.solve();test.verifyClass(value,'double');
            test.verifyEqual(value,[1;7]/11,'AbsTol',3e-15);
        end

        function explicitZeroImaginaryPartRebindsComplexFactors(test)
            matrix=[4,1;1,3];candidate=complex(matrix,zeros(2));
            test.assertFalse(isreal(candidate),'Fixture requests explicit complex storage with zero imaginary entries.');
            solver=preparedSolver(matrix,1e-12);
            assertRebound(test,solver,candidate);
            test.verifyFalse(isreal(solver.Lhs));
            test.verifyEqual(solver.solve(),[1;7]/11,'AbsTol',3e-15);
            assertRebound(test,solver,matrix);
            test.verifyTrue(isreal(solver.Lhs));
            test.verifyEqual(solver.solve(),[1;7]/11,'AbsTol',3e-15);
        end

        function identicalRepresentationRetainsPreparedFactors(test)
            matrix=sparse([4,1;1,3]);solver=preparedSolver(matrix,1e-12);
            hash=solver.LhsHash;solver.setLhs(matrix);
            test.verifyTrue(solver.IsPrecomputed);
            test.verifyNotEmpty(solver.Decomp.data);
            test.verifyEqual(solver.LhsHash,hash);
            test.verifyEqual(full(solver.solve()),[1;7]/11,'AbsTol',3e-15);
        end
    end
end

function solver=preparedSolver(matrix,tolerance)
solver=mdemat.common.linalg.DirectSolver(method="direct",recordHash=true,tol=tolerance);
solver.setLhs(matrix);solver.setRhs([1;2]);solver.precompute();
end

function assertRebound(test,solver,candidate)
% Value equality is insufficient: the actual private binding must preserve
% the caller's declared representation and invalidate its old decomposition.
previousHash=solver.LhsHash;
solver.setLhs(candidate);
test.verifyClass(solver.Lhs,class(candidate));
test.verifyEqual(issparse(solver.Lhs),issparse(candidate));
test.verifyEqual(isreal(solver.Lhs),isreal(candidate));
test.verifyEqual(solver.Lhs,candidate);
test.verifyFalse(solver.IsPrecomputed);
test.verifyEmpty(solver.Decomp.data);
test.verifyNotEqual(solver.LhsHash,previousHash);
test.verifyEqual(solver.LhsHash,mdemat.utils.base.hash(candidate));
end
