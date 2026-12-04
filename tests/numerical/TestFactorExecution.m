classdef TestFactorExecution < matlab.unittest.TestCase
    methods (Test)
        function continuationMatchesUninterruptedFactors(test)
            F=mdemat.data.lowrank.MatrixFactors([1;0;0],1,[1;0]);
            G=mdemat.data.lowrank.MatrixFactors([0;1;0],1,[0;1]);
            rhs=@(~,~)G;
            direct=mdemat.common.lowrank.evolveAdaptive(F,rhs,[0,.3],.1,RelativeTolerance=0);
            [~,partial,saved]=mdemat.common.lowrank.evolveAdaptive(F,rhs,[0,.3],.1, ...
                maxSteps=1,RelativeTolerance=0);
            test.verifyFalse(partial.Completed);
            [actual,report]=mdemat.common.lowrank.evolveAdaptive(F,rhs,[0,.3],.1, ...
                continuation=saved,RelativeTolerance=0);
            test.verifyTrue(report.Completed);
            test.verifyEqual(actual.materialize(),direct.materialize(),AbsTol=3e-14);
            test.verifyEqual(report.Execution.AcceptedIndex,3);
        end
        function matrixFreeSeparatedActionsPreserveComplexAdjoint(test)
            U=[1+2i,0;0,1;2,0]; V=[1,2i;0,1;1-1i,0;0,2];
            F=mdemat.data.lowrank.MatrixFactors(U,[2,1i;0,1],V);
            L=[1,2i,0;0,3,1;1,0,2];R=diag([1i,2,-1,3]);
            expected=L*F.materialize()*R';
            actual=mdemat.common.lowrank.applySeparated({@(X)L*X},{@(X)R*X},F);
            test.verifyEqual(actual.materialize(),expected,AbsTol=1e-12);
            test.verifyError(@()mdemat.common.lowrank.applySeparated({@(X)X(1,:)},{R},F), ...
                'mdemat:lowrank:OperatorAction');
        end
        function fixedStepRejectsNoncanonicalBasis(test)
            F=mdemat.data.lowrank.MatrixFactors([2;0],1,[1;0]);
            test.verifyError(@()mdemat.common.lowrank.stepFixedRank(F,@(~,Y)Y,[0,.1]), ...
                'mdemat:lowrank:OrthonormalFactors');
        end
        function resumeBindsTheAlgorithmAndPhysicalMetrics(test)
            F=mdemat.data.lowrank.MatrixFactors([1;0],1,[1;0]);
            [~,~,saved]=mdemat.common.lowrank.evolveAdaptive(F,@(~,Y)Y,[0,.2],.1, ...
                maxSteps=1,RelativeTolerance=0);
            test.verifyError(@()mdemat.common.lowrank.evolveAdaptive(F,@(~,Y)Y,[0,.2],.1, ...
                continuation=saved,RelativeTolerance=1e-3),'mdemat:execution:InvalidContinuation');
            test.verifyError(@()mdemat.common.lowrank.evolveFixedRank(F,@(~,Y)Y,[0,.2],.1, ...
                continuation=saved),'mdemat:execution:InvalidContinuation');
            test.verifyError(@()mdemat.common.lowrank.evolveAdaptive(F,@(~,Y)Y,[0,.2],.1, ...
                continuation=struct('Wrong',1)),'mdemat:execution:InvalidContinuation');
        end
    end
end
