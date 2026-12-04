classdef TestLuPivotPolicy < matlab.unittest.TestCase
    methods (Test)
        function nativeDefaultAndCanonicalShorthandAreExplicit(test)
            solver=mdemat.common.linalg.DirectSolver();
            test.verifyEqual(solver.LuPivotTolerance,[0.1,0.001]);
            policy=solver.settings();test.verifyEqual(policy.luPivotTolerance,[0.1,0.001]);
            solver=mdemat.common.linalg.DirectSolver(luPivotTolerance=0.02);
            test.verifyEqual(solver.LuPivotTolerance,[0.02,0.001]);
            solver=mdemat.common.linalg.DirectSolver(luPivotTolerance=[0.1;1e-8]);
            test.verifyEqual(solver.LuPivotTolerance,[0.1,1e-8]);
            for invalid={[],[0.1,0.01,0.001],ones(2),[-1,0],[0,1.1], ...
                    [NaN,0],[Inf,0],[0,complex(0,1)],"small",true}
                test.verifyError(@()mdemat.common.linalg.DirectSolver(luPivotTolerance=invalid{1}), ...
                    'mdemat:linalg:LuPivotTolerance');
            end
        end

        function optionChangesInvalidateFactorsAndInvalidChangesAreAtomic(test)
            matrix=sparse([4,1;-2,3]);known=[2;-1];
            solver=mdemat.common.linalg.DirectSolver(method="direct",recordHash=true,tol=1e-12);
            solver.setLhs(matrix);solver.setRhs(matrix*known);solver.solve();
            old=solver.settings();hash=solver.LhsHash;
            test.verifyError(@()solver.setOptions(struct('luPivotTolerance',[NaN,0])), ...
                'mdemat:linalg:LuPivotTolerance');
            test.verifyEqual(solver.settings(),old);test.verifyTrue(solver.IsPrecomputed);
            test.verifyEqual(solver.LhsHash,hash);test.verifyEqual(solver.Lhs,matrix);
            solver.setOptions(struct('luPivotTolerance',[0.1,1e-8]));
            test.verifyFalse(solver.IsPrecomputed);test.verifyEmpty(solver.Decomp.data);
            test.verifyEqual(solver.LhsHash,hash);test.verifyEqual(solver.Lhs,matrix);
            [value,report]=solver.solve();test.verifyEqual(value,known,'AbsTol',3e-14);
            test.verifyTrue(report.converged);test.verifyEqual(report.decompositionType,'lu');
        end

        function sparseBorderWithMixedUnitsAndMultipleComplexRhsHasKnownSolution(test)
            count=41;epsilon=1e-6;
            skew=spdiags([-ones(count,1),ones(count,1)],[-1,1],count,count);
            coupling=sparse(1,1,1,count,1);
            base=[epsilon*speye(count)+skew,coupling;-coupling.',sparse(1,1)];
            units=logspace(-3,3,count+1).';
            matrix=base*spdiags(units,0,count+1,count+1);
            exactScaled=[sin((1:count+1).'),cos((1:count+1).')+1i*sin((1:count+1).'/3)];
            known=exactScaled./units;rhs=base*exactScaled;
            solver=mdemat.common.linalg.DirectSolver(method="direct",tol=1e-10, ...
                luPivotTolerance=[0.1,1e-8]);
            [value,report]=solver.solve(A=matrix,b=rhs);
            test.verifyTrue(report.converged);test.verifyLessThanOrEqual(report.relativeResidual,1e-10);
            test.verifyEqual(units.*value,exactScaled,'AbsTol',2e-9);
            test.verifyTrue(issparse(solver.Lhs));test.verifyEqual(report.decompositionType,'lu');
            % Adding a finite imaginary diagonal tests the actual complex
            % coefficient path, not only a real matrix with complex RHS.
            complexBase=base+1i*epsilon*speye(count+1);
            complexMatrix=complexBase*spdiags(units,0,count+1,count+1);
            [value,report]=solver.solve(A=complexMatrix,b=complexBase*exactScaled);
            test.verifyTrue(report.converged);
            test.verifyEqual(units.*value,exactScaled,'AbsTol',2e-9);
        end

        function defaultAndDensePoliciesKeepNativeSelectionAndCustomSparseUsesLu(test)
            matrices={full([4,1;-2,3]),speye(3),sparse([4,1;1,3])};
            for index=1:numel(matrices)
                matrix=matrices{index};known=(1:size(matrix,1)).';native=decomposition(matrix);
                solver=mdemat.common.linalg.DirectSolver(method="direct");
                if ~issparse(matrix),solver.setOptions(struct('luPivotTolerance',[0.1,1e-8]));end
                [value,report]=solver.solve(A=matrix,b=matrix*known);
                test.verifyEqual(report.decompositionType,char(native.Type));
                test.verifyEqual(value,known,'AbsTol',4e-14);
            end
            matrix=sparse([4,1;1,3]);known=[1;2];
            solver=mdemat.common.linalg.DirectSolver(method="direct",luPivotTolerance=[0.1,1e-8]);
            [value,report]=solver.solve(A=matrix,b=matrix*known);
            test.verifyEqual(report.decompositionType,'lu');
            test.verifyEqual(value,known,'AbsTol',4e-14);
        end

        function inconsistentSystemCannotBeAcceptedByChangingPivotThreshold(test)
            solver=mdemat.common.linalg.DirectSolver(method="direct",luPivotTolerance=[0.1,1e-8]);
            solver.setLhs(sparse([1,1;2,2]));solver.setRhs([1;3]);
            % Rank-one rows and nonproportional data have no solution.
            % Native diagnostics remain visible; a bad result cannot pass
            % the independently checked original-equation residual.
            test.verifyError(@()solver.solve(),'mdemat:linalg:ConvergenceFailed');
        end

        function concretePoliciesRoundTripWithoutNativeFactors(test)
            names=["be","sdirk2","bdf3"];
            for name=names
                method=mdemat.common.dae.structured.createIntegrator(name,1, ...
                    linOpts=struct('method','direct','luPivotTolerance',[0.1,1e-8]));
                record=mdemat.common.dae.structured.snapshotIntegrator(method);
                test.verifyEqual(record.schemaVersion,3);
                verifyLeafVersion(test,record.linearSolvers.main,1);
                restored=mdemat.common.dae.structured.restoreIntegrator(record);
                verifySolverPolicy(test,restored.Solver,[0.1,1e-8]);
                if isprop(restored,'AugmentSolver'),verifySolverPolicy(test,restored.AugmentSolver,[0.1,1e-8]);end
            end
        end

        function olderLinearPolicyLeavesImportTheOriginalNativeDefault(test)
            scaffold=mdemat.common.dae.structured.snapshotIntegrator(mdemat.common.dae.structured.BeIntegrator(1));
            old=struct('nnzTh',17,'condTh',1e7,'maxIter',47,'tol',2e-9,'restart',11, ...
                'recordHash',true,'method','gmres','preconditioner','none','absoluteTolerance',3e-13);
            version3=historical(scaffold);version3.linearSolvers.main=struct('version',3,'settings',old);
            restored=mdemat.common.dae.structured.restoreIntegrator(version3);
            expected=old;expected.luPivotTolerance=[0.1,0.001];
            test.verifyEqual(restored.stagePolicy(0),mdemat.common.linalg.linearSolverPolicy(expected));
            legacy=historical(scaffold);
            legacy.linearSolvers.main=struct('nnzTh',17,'condTh',1e7, ...
                'options',struct('maxIter',47,'tol',2e-9,'restart',11));
            restored=mdemat.common.dae.structured.restoreIntegrator(legacy);
            policy=restored.stagePolicy(0);test.verifyEqual(policy.luPivotTolerance,[0.1,0.001]);
            test.verifyEqual(policy.nnzTh,17);test.verifyEqual(policy.maxIter,47);
            root=mdemat.utils.environment.projectRoot();
            frozen=mdemat.utils.io.readRecord(fullfile(root,'tests','fixtures','records','ode-BeIntegrator.mat'));
            restored=mdemat.common.dae.structured.restoreIntegrator(frozen);
            policy=restored.stagePolicy(0);test.verifyEqual(policy.luPivotTolerance,[0.1,0.001]);
            test.verifyEqual(restored.U0,frozen.history);
        end

        function linearPolicyVersionsRetainClosedFieldGrammars(test)
            record=historical(mdemat.common.dae.structured.snapshotIntegrator(mdemat.common.dae.structured.BeIntegrator(1)));
            settings=struct('nnzTh',1e5,'condTh',Inf,'maxIter',1000,'tol',1e-8,'restart',50, ...
                'recordHash',false,'method','auto','preconditioner','legacy','absoluteTolerance',0,'luPivotTolerance',[.1,.001]);
            record.linearSolvers.main=struct('version',4,'settings',settings);
            bad=record;bad.linearSolvers.main.settings=rmfield(bad.linearSolvers.main.settings,'luPivotTolerance');
            test.verifyError(@()mdemat.common.dae.structured.restoreIntegrator(bad),'mdemat:ode:InvalidCheckpoint');
            bad=record;bad.linearSolvers.main.settings.luPivotTolerance=[NaN,0];
            test.verifyError(@()mdemat.common.dae.structured.restoreIntegrator(bad),'mdemat:ode:InvalidCheckpoint');
            bad=record;bad.linearSolvers.main.version=3;
            test.verifyError(@()mdemat.common.dae.structured.restoreIntegrator(bad),'mdemat:ode:InvalidCheckpoint');
            bad=record;bad.linearSolvers.main.version=5;
            test.verifyError(@()mdemat.common.dae.structured.restoreIntegrator(bad),'mdemat:ode:InvalidCheckpoint');
        end
    end
end

function verifyLeafVersion(test,description,version)
if iscell(description)
    for index=1:numel(description),verifyLeafVersion(test,description{index},version);end
else
    test.verifyEqual(description.Format,'mdemat.stageLinearPolicy');
    test.verifyEqual(description.Version,version);
    test.verifyEqual(description.Policy.luPivotTolerance,[0.1,1e-8]);
end
end

function verifySolverPolicy(test,solver,pivot)
if iscell(solver)
    for index=1:numel(solver),verifySolverPolicy(test,solver{index},pivot);end
else
    if isstruct(solver),policy=solver.PendingPolicy;else,policy=solver.settings();end
    test.verifyEqual(policy.luPivotTolerance,pivot);test.verifyEmpty(solver.Lhs);
    test.verifyFalse(solver.IsPrecomputed);
    if isa(solver,'mdemat.common.linalg.LinearSolver'),test.verifyEmpty(solver.Decomp.data);end
end
end

function record=historical(record)
record.schemaVersion=2;record=rmfield(record,'algorithm');
record.method=strrep(record.method,'mdemat.common.dae.structured.','mdemat.common.ode.');
end
