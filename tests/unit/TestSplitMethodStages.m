classdef TestSplitMethodStages < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixtures(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')),'fixtures','methods')));
        end
    end
    methods (Test)
        function actualOrdinaryFactorsAndDerivedCompositionAreUsed(test)
            A=[0,1;-2,0];B=[-1,0;1,-3];u=[1;2];h=.1;
            factors={mdemat.common.ode.FeIntegrator(),mdemat.common.ode.FeIntegrator()};
            equations={struct('Linear',A),struct('Linear',B)};
            original=mdemat.common.splitting.LieTrotterIntegrator(factors=factors);
            reversed=ReversedLieProbe(factors);
            a=original.applySubflow(equations,u,0,h);
            b=reversed.applySubflow(equations,u,0,h);
            test.verifyEqual(a,(eye(2)+h*B)*(eye(2)+h*A)*u,AbsTol=2e-15);
            test.verifyEqual(b,(eye(2)+h*A)*(eye(2)+h*B)*u,AbsTol=2e-15);
            process=mdemat.common.splitting.composeFlows(factors,algorithm=reversed);
            [c,report]=mdemat.common.execution.evolve(equations,u,[0,h],process,stepSize=h);
            test.verifyEqual(c,b,AbsTol=2e-15);test.verifyEqual(report.AcceptedSteps,1);
            test.verifyEqual(reversed.PlanCalls,2);
            test.verifyEmpty(factors{1}.Time);test.verifyEqual(factors{1}.AcceptedSteps,0);
        end
        function formulaHalfStepsSurviveAdjacentFloatingEpochs(test)
            epochs=[];h=eps(1);
            flow=struct('ApplySubflow',@advance,'WorkValueSafe',true,'StateValueSafe',true);
            identity=struct('ApplySubflow',@noop,'WorkValueSafe',true,'StateValueSafe',true);
            process=mdemat.common.splitting.composeFlows({flow,identity});
            [value,report]=mdemat.common.execution.evolve([],0,[1,1+h],process,stepSize=h);
            test.verifyEqual(value,h);test.verifyEqual(epochs,[1,h/2;1,h/2]);
            test.verifyEqual(report.AcceptedSteps,1);
            function [x,w,info]=advance(~,x,t,dt,w)
                epochs(end+1,:)=[t,dt];x=x+dt;info=struct('Accepted',true);
            end
            function [x,w,info]=noop(~,x,~,~,w)
                info=struct('Accepted',true);
            end
        end
        function intervalOnlyFactorsRejectAnUnrepresentableHalfStep(test)
            flow=struct('Advance',@(~,x,~,w)deal(x,w,struct('Accepted',true)));
            process=mdemat.common.splitting.composeFlows({flow,flow});
            test.verifyError(@()mdemat.common.execution.evolve([],0,[1,1+eps(1)],process,stepSize=eps(1)), ...
                'mdemat:execution:NoTimeProgress');
        end
        function candidateConfigurationRestoresTheActualTrustedVariant(test)
            factors={mdemat.common.ode.FeIntegrator(),mdemat.common.ode.BeIntegrator()};
            original=ReversedLieProbe(factors);record=original.snapshot();
            prototype=ReversedLieProbe({mdemat.common.ode.FeIntegrator(),mdemat.common.ode.BeIntegrator()});
            restored=mdemat.common.splitting.restoreIntegrator(record,prototype=prototype);
            equations={struct('Linear',-.2),struct('Linear',-.5)};
            test.verifyEqual(restored.applySubflow(equations,1,0,.1), ...
                (1-.02)/(1+.05),AbsTol=3e-15);
            test.verifyEqual(restored.PlanCalls,1);
            test.verifyError(@()mdemat.common.splitting.restoreIntegrator(record),'mdemat:ode:UnsupportedCheckpoint');
        end
        function builtinCandidateTreeRoundTripsWithoutAClassLoader(test)
            original=mdemat.common.splitting.StrangIntegrator(factors= ...
                {mdemat.common.ode.Exrk4Integrator(),mdemat.common.ode.BeIntegrator()});
            restored=mdemat.common.splitting.restoreIntegrator(original.snapshot());
            equations={struct('Linear',-.2),struct('Linear',-.5)};
            test.verifyEqual(restored.applySubflow(equations,1,0,.1), ...
                original.applySubflow(equations,1,0,.1),AbsTol=1e-15);
            record=original.snapshot();record.algorithm.Class='untrusted.constructor';
            test.verifyError(@()mdemat.common.splitting.restoreIntegrator(record),'mdemat:ode:UnsupportedCheckpoint');
        end
        function multistepHistoryCannotBeRestartedAsAnOrdinaryFlow(test)
            method=mdemat.common.splitting.StrangIntegrator(factors= ...
                {mdemat.common.ode.FeIntegrator(),mdemat.common.ode.Bdf2Integrator()});
            test.verifyError(@()method.applySubflow({struct('Linear',-1),struct('Linear',-1)},1,0,.1), ...
                'mdemat:ode:UnsupportedSplitFactor');
        end
        function rejectedDeepRestoreRollsBackBeforeTheCallerCanInspectTheTree(test)
            factors={mdemat.common.dae.structured.BeIntegrator(1), ...
                mdemat.common.dae.structured.Exrk4Integrator(1)};
            method=mdemat.common.splitting.StrangIntegrator(factors=factors);u=1;
            method.setTimeStep(dt=.1);method.update(u);u=method.step(L={-.2,-.5});method.advance();
            old=method.snapshot();
            method.setTimeStep(dt=.1);method.update(u);method.step(L={-.2,-.5});method.advance();
            before=method.snapshot();
            bad=old;bad.factors{2}.acceptedStepSizes=-1;
            test.verifyError(@()method.restore(bad),'mdemat:ode:InvalidCheckpoint');
            test.verifyEqual(method.snapshot(),before);
        end
    end
end
