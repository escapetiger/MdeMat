classdef TestTemporalOwnerTransactions < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixtures(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(mfilename('fullpath'))));
        end
    end
    methods (Test)
        function ordinaryCandidatesAreValidatedBeforeTheAcceptedTuple(test)
            cases={"shape",'mdemat:ode:InvalidEvolution';"report",'mdemat:ode:InvalidStepReport'; ...
                "inner",'mdemat:ode:InvalidStepReport';"numericAccepted",'mdemat:ode:InvalidStepReport'; ...
                "nonfinite",'mdemat:ode:InvalidEvolution'; ...
                "reject",'mdemat:ode:RejectedStep';"history",'mdemat:ode:InvalidContinuation'; ...
                "precision",'mdemat:ode:InvalidEvolution'};
            initial=[1;2];
            for k=1:size(cases,1)
                method=EndpointContractProbe(cases{k,1});method.initialize(struct('Linear',-eye(2)),initial,0);
                test.verifyError(@()method.advance(.1),cases{k,2});
                test.verifyEqual(method.State,initial);test.verifyEqual(method.Time,0);test.verifyEqual(method.AcceptedSteps,0);
                saved=method.snapshot();test.verifyEmpty(saved.MethodState);test.verifyEqual(method.Status,"FAILED");
            end
        end
        function residualCandidatesKeepConsistentHistoryOnRejection(test)
            cases={"shape",'mdemat:dae:InvalidEvolution';"report",'mdemat:dae:InvalidStepReport'; ...
                "inner",'mdemat:dae:InvalidStepReport';"numericAccepted",'mdemat:dae:InvalidStepReport'; ...
                "nonfinite",'mdemat:dae:InvalidEvolution'; ...
                "reject",'mdemat:dae:RejectedStep';"history",'mdemat:dae:InvalidContinuation'; ...
                "precision",'mdemat:dae:InvalidEvolution'};
            initial=[1;2];problem=struct('Residual',@(~,y,d)d+y);
            for k=1:size(cases,1)
                method=ResidualEndpointContractProbe(cases{k,1});method.initialize(problem,initial,-initial,0);
                test.verifyError(@()method.advance(.1),cases{k,2});
                test.verifyEqual(method.State,initial);test.verifyEqual(method.Derivative,-initial);
                test.verifyEqual(method.Time,0);test.verifyEqual(method.AcceptedSteps,0);
            end
        end
        function ordinaryPromotionAppliesToTheOwnedHistory(test)
            method=EndpointContractProbe("promote");method.initialize(struct('Linear',-1),single(1),0);
            value=method.advance(.1);test.verifyClass(value,'double');
            record=method.snapshot();test.verifyEqual(record.MethodState.Shape,[1,1]);
            test.verifyEqual(record.Time,.1);test.verifyEqual(record.AcceptedSteps,1);
        end
        function structuredCallbacksCannotResetAnyRealMethodFamily(test)
            factories={@mdemat.common.dae.structured.BeIntegrator,@mdemat.common.dae.structured.FeIntegrator, ...
                @mdemat.common.dae.structured.Exrk4Integrator,@mdemat.common.dae.structured.Sdirk2Integrator, ...
                @mdemat.common.dae.structured.Ars222Integrator,@mdemat.common.dae.structured.Bdf2Integrator, ...
                @mdemat.common.dae.structured.Bdf3Integrator};
            for k=1:numel(factories)
                method=factories{k}(.5);method.setTimeStep(dt=.1);method.update(1);
                before=method.captureWorkspace();
                test.verifyError(@()method.step(M=1,F=@resetFromCallback),'mdemat:ode:RunInProgress');
                after=method.captureWorkspace();test.verifyEqual(after,before);
                value=method.step(M=1,L=-1);test.verifyTrue(isfinite(value));
                test.verifyEqual(method.Time,before.Values.Time);test.verifyEqual(method.U0,before.Values.U0);
            end
            function value=resetFromCallback(state)
                method.reset();value=-state;
            end
        end
        function failureAfterFactorizationRestoresTheActualLinearCache(test)
            method=mdemat.common.dae.structured.BeIntegrator(.5);method.setTimeStep(dt=.1);method.update(1);
            method.step(M=1,L=-1);linear=method.Solver;factor=linear.Decomp;before=method.captureWorkspace();
            test.verifyError(@()method.step(M=2,F=@explode),'mdemat:test:StageFailure');
            test.verifySameHandle(method.Solver,linear);test.verifyEqual(linear.Decomp,factor);
            test.verifyEqual(method.captureWorkspace(),before);
            test.verifyEqual(method.step(M=1,L=-1),1/1.1,AbsTol=2e-14);
            function value=explode(~)
                error('mdemat:test:StageFailure','Deliberate source failure after preparation.');value=[]; %#ok<UNRCH>
            end
        end
        function constructorDoesNotCallAnUnfinishedLeafReset(test)
            method=ConstructorResetProbe();test.verifyEqual(method.Resets,0);test.verifyEqual(method.Parameter,7);
            method.reset();test.verifyEqual(method.Resets,1);
            method.setTimeStep(dt=.1);method.update(1);test.verifyEqual(method.step(L=-1),1/1.1,AbsTol=2e-14);
        end
        function actualFullStructuredFormulaRemainsAnExtensionPoint(test)
            method=StructuredCompleteStepProbe();method.setTimeStep(dt=.1);method.update(1);
            test.verifyEqual(method.step(L=-1),2/1.1,AbsTol=2e-14);test.verifyEqual(method.Calls,1);
            test.verifyEqual(method.U0,{1});test.verifyEqual(method.Time.Now,0);
        end
        function candidateOnlyCompositionHasNoFabricatedAcceptedWorkspace(test)
            method=mdemat.common.splitting.LieTrotterIntegrator(factors={ ...
                mdemat.common.ode.FeIntegrator(),mdemat.common.ode.FeIntegrator()});
            test.verifyEmpty(method.Time);
            test.verifyError(@()finished(method),'mdemat:splitting:NoAcceptedWorkspace');
            test.verifyError(@()history(method),'mdemat:splitting:NoAcceptedWorkspace');
            test.verifyError(@()method.setTimeStep(dt=.1),'mdemat:splitting:NoAcceptedWorkspace');
        end
        function validatedGenericTableauxAndReadOnlyStateAreSeparate(test)
            method=mdemat.common.dae.structured.ExrkIntegrator(2,.5);
            tableau=struct('A',[0,0;1,0],'b',[.5,.5],'c',[0,1]);method.configureCoefficients(tableau);
            bad=tableau;bad.A(1,2)=1;
            test.verifyError(@()method.configureCoefficients(bad),'mdemat:ode:InvalidTableau');
            test.verifyEqual(method.A,tableau.A);
            meta=metaclass(method);names=string({meta.PropertyList.Name});
            property=meta.PropertyList(names=="U0");test.verifyEqual(property.SetAccess,'protected');
            method.setTimeStep(dt=.1);method.update(1);test.verifyEqual(method.step(L=-1),.905,AbsTol=eps);
        end
    end
end
function value=finished(method),value=method.IsFinished;end
function value=history(method),value=method.U0;end
