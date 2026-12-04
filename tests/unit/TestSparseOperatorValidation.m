classdef TestSparseOperatorValidation < matlab.unittest.TestCase
    % Global sparse operators must not require dense logical entry masks.
    methods (Test)
        function ordinarySparseMassRejectsNonfiniteStoredEntriesBeforeCommit(test)
            for entry={NaN,Inf,-Inf,complex(1,Inf),complex(NaN,2)}
                mass=speye(3)+sparse(2,3,entry{1},3,3);
                for matrix={mass,full(mass)}
                    method=mdemat.common.ode.BeIntegrator();
                    method.initialize(struct('Mass',matrix{1},'Linear',-speye(3)),ones(3,1),0);
                    before=method.snapshot();
                    test.verifyError(@()method.advance(.1),'mdemat:ode:InvalidMass');
                    test.verifyEqual(method.snapshot(),before);
                end
            end
        end

        function ordinaryLargeSparseMassUsesItsDeclaredCoefficientEquation(test)
            count=60000;initial=sin((1:count).'/count);identity=speye(count);step=.1;
            for factor=[1,2]
                problem=struct('Linear',-3*identity);
                if factor==2,problem.Mass=2*identity;end
                method=mdemat.common.ode.BeIntegrator();
                [value,report]=method.solve(problem,initial,[0,step],dt=step);
                expected=factor/(factor+3*step)*initial;
                test.verifyEqual(value,expected,'AbsTol',3e-15);
                test.verifyEqual(string(report.Status),"COMPLETED");
                test.verifyEqual(report.AcceptedSteps,1);
                test.verifyEqual(method.Time,step);
                test.verifyEqual(method.AcceptedSteps,1);
            end
        end

        function finiteSparseEntriesPreserveTypesAndScalarSemantics(test)
            solver = mdemat.common.linalg.DirectSolver();
            for matrix = {sparse(3,3), speye(3), single(speye(3)), ...
                    sparse(1,1,complex(.8*realmax,.8*realmax),1,1)}
                value = matrix{1};
                solver.setLhs(value);
                solver.setRhs(value);
                test.verifyEqual(solver.Lhs,value);
                test.verifyEqual(solver.Rhs,value);
                test.verifyTrue(issparse(solver.Lhs));
                test.verifyClass(solver.Lhs,class(value));
            end
            for value = {0, 2-3i, complex(.8*realmax,.8*realmax)}
                solver.setLhs(value{1});
                solver.setRhs(value{1});
                test.verifyEqual(solver.Lhs,value{1});
                test.verifyEqual(solver.Rhs,value{1});
            end
        end

        function sparseNonfiniteRealAndImaginaryEntriesAreRejectedAtomically(test)
            solver = mdemat.common.linalg.DirectSolver();
            solver.setLhs(speye(3));
            solver.setRhs(sparse([1;2;3]));
            for value = {NaN, Inf, -Inf, complex(1,Inf), complex(NaN,2)}
                bad = sparse(2,3,value{1},3,3);
                test.verifyError(@()solver.setLhs(bad),'mdemat:linalg:NonfiniteSystem');
                test.verifyError(@()solver.setRhs(bad),'mdemat:linalg:NonfiniteSystem');
                test.verifyEqual(solver.Lhs,speye(3));
                test.verifyEqual(solver.Rhs,sparse([1;2;3]));
            end
        end

        function largeSparseDiagonalValidationAndSolvesRetainSparseStorage(test)
            count = 20000;
            matrix = 2*speye(count);
            rhs = sparse((1:count)',ones(count,1),ones(count,1),count,1);
            storage = whos('matrix','rhs');
            test.verifyLessThan(sum([storage.bytes]),64*count);
            solver = mdemat.common.linalg.DirectSolver(method="direct");
            solver.setLhs(matrix);
            solver.setRhs(rhs);
            [value,report] = solver.solve();
            test.verifyTrue(issparse(solver.Lhs));
            test.verifyEqual(nnz(solver.Lhs),count);
            test.verifyEqual(full(value),.5*ones(count,1),'AbsTol',2e-15);
            test.verifyTrue(report.converged);
            [value,report] = mdemat.common.linalg.solveKrylov(matrix,rhs, ...
                method="gmres",restart=2,maxIter=2,tol=1e-12);
            test.verifyEqual(full(value),.5*ones(count,1),'AbsTol',2e-14);
            test.verifyTrue(report.converged);
        end

        function timeOnlySparseOperatorUsesTheDeclaredMatrix(test)
            count = 20000;
            mass = speye(count);
            method = mdemat.common.dae.structured.FeIntegrator(1);
            method.setTimeStep(dt=.1);
            method.update(ones(count,1));
            value = method.step(M=mass, ...
                L=struct('timeFunction',@(time)-(1+0*time)*mass));
            test.verifyEqual(value,.9*ones(count,1),'AbsTol',2e-15);
            test.verifyTrue(issparse(method.Solver.Lhs));
        end

        function largeSparsePhysicalCoreWithFullConstraintsKeepsSparseAugmentation(test)
            count = 20000;
            mass = speye(count);
            coupling = zeros(count,1);
            coupling([1,end]) = [1;2];
            constraint = zeros(1,count);
            constraint([1,end]) = [1,-1];
            exact = [ones(count,1);3];
            % u=1, lambda=3 is an equilibrium of u'=-u+P*lambda+S,
            % with A*u+2*lambda=6. The independent oracle is this state.
            method = mdemat.common.dae.structured.BeIntegrator(1);
            method.setTimeStep(dt=.1);
            method.update(exact);
            value = method.step(M=mass,L=-mass,P=coupling,A=constraint, ...
                B=2,C=6,S=ones(count,1)-3*coupling);
            test.verifyEqual(value,exact,'AbsTol',2e-12);
            matrix = method.Solver.Lhs;
            storage = whos('matrix');
            test.verifyTrue(issparse(matrix));
            test.verifyEqual(size(matrix),[count+1,count+1]);
            test.verifyEqual(nnz(matrix),count+5);
            test.verifyLessThan(storage.bytes,96*count);
        end

        function timeOnlySparseNonfiniteOperatorsKeepThePublicError(test)
            for value = {NaN, Inf, complex(1,Inf), complex(NaN,2)}
                matrix = sparse(2,1,value{1},3,3);
                method = mdemat.common.dae.structured.FeIntegrator(1);
                method.setTimeStep(dt=.1);
                method.update(ones(3,1));
                declaration = struct('timeFunction',@(time)(1+0*time)*matrix);
                test.verifyError(@()method.step(L=declaration), ...
                    'mdemat:ode:InvalidTimeFunctionValue');
            end
        end

        function sparseMassCheckpointValidationRetainsOperatorsAndRejectsCorruption(test)
            count = 20000;
            mass = speye(count);
            method = mdemat.common.dae.structured.FeIntegrator(1);
            method.setTimeStep(dt=.1);
            method.update(ones(count,1));
            method.step(M=@(time)(1+time)*mass);
            method.advance();
            record = mdemat.common.dae.structured.snapshotIntegrator(method);
            restored = mdemat.common.dae.structured.restoreIntegrator(record);
            test.verifyTrue(issparse(record.massLhs));
            test.verifyEqual(restored.MLhs,1.1*mass);
            test.verifyEqual(restored.MRhs,method.MRhs);
            bad = record;
            bad.massLhs(1,2) = complex(1,Inf);
            test.verifyError(@()mdemat.common.dae.structured.restoreIntegrator(bad), ...
                'mdemat:ode:InvalidCheckpoint');
            bad = record;
            bad.massRhs = sparse(1,2,NaN,count,count);
            test.verifyError(@()mdemat.common.dae.structured.restoreIntegrator(bad), ...
                'mdemat:ode:InvalidCheckpoint');
        end
    end
end
