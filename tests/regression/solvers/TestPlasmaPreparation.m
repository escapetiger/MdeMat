classdef TestPlasmaPreparation < matlab.unittest.TestCase
    methods (Test)
        function prepareNeverInitializesOrOverwritesAcceptedStandardFields(test)
            [state,scheme,config]=TestPlasmaPreparation.fixture(false);
            scheme.initialize(state);TestPlasmaPreparation.advance(scheme,state);
            state.Coefs.T0=1.7;state.Coefs.rhoi=0.91*state.Coefs.rhoi;
            state.Dofs.P=state.Dofs.P+0.13;state.Dofs.E=state.Dofs.E-0.17;
            before=struct('Dofs',state.Dofs,'Coefs',state.Coefs,'History',state.History);
            clock=scheme.TDisc.snapshot();
            config.ic=@unexpectedInitial;config.rhoi=@unexpectedInitial;
            replacement=mdemat.application.plasma.DghsScheme(config=config);
            replacement.TDisc=mdemat.common.splitting.restoreIntegrator(clock);
            replacement.prepare(state);
            test.verifyEqual(state.Dofs,before.Dofs);test.verifyEqual(state.Coefs,before.Coefs);test.verifyEqual(state.History,before.History);
            test.verifyEqual(replacement.TDisc.snapshot(),clock);
            test.verifyNotEmpty(replacement.Adjoint);test.verifyNotEmpty(replacement.Multiplier);
        end
        function prepareNeverRefitsAcceptedApEquilibriumOrPoisson(test)
            [state,scheme,config]=TestPlasmaPreparation.fixture(true);
            scheme.initialize(state);TestPlasmaPreparation.advance(scheme,state);
            state.Coefs.T0=1.3;state.Coefs.rhoInf=1.1*state.Coefs.rhoInf;
            state.Coefs.phiInf=state.Coefs.phiInf+0.17;state.Coefs.sqrtRhoInf=0.9*state.Coefs.sqrtRhoInf;
            state.Dofs.Psi=state.Dofs.Psi+0.13;state.Dofs.Q=state.Dofs.Q-0.17;
            before=struct('Dofs',state.Dofs,'Coefs',state.Coefs,'History',state.History);
            clock=scheme.TDisc.snapshot();
            config.ic=@unexpectedInitial;config.rhoi=@unexpectedInitial;
            config.rhoInf=@unexpectedInitial;config.phiInf=@unexpectedInitial;
            replacement=mdemat.application.plasma.ApDghsScheme(config=config);
            replacement.TDisc=mdemat.common.splitting.restoreIntegrator(clock);replacement.prepare(state);
            test.verifyEqual(state.Dofs,before.Dofs);test.verifyEqual(state.Coefs,before.Coefs);test.verifyEqual(state.History,before.History);
            test.verifyEqual(replacement.TDisc.snapshot(),clock);
            test.verifyNotEmpty(replacement.xOpAAmb);test.verifyNotEmpty(replacement.MultAmb);
        end
        function coldPreparedStandardContinuationMatchesUninterrupted(test)
            TestPlasmaPreparation.continuation(test,false);
        end
        function coldPreparedApContinuationMatchesUninterrupted(test)
            TestPlasmaPreparation.continuation(test,true);
        end
    end
    methods (Static,Access=private)
        function [state,scheme,config]=fixture(ap)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],3);
            e=mdemat.common.fem.orthotopeExpansion(1,1,representation="nodal");
            x=mdemat.common.fem.Space(mesh,e);v=mdemat.common.spm.hermiteSpace(1,4);
            config=struct('tFinal',0.04,'dt',0.02,'cfl',[],'nh',4,'epsilon',0.4,'useFilter',false);
            config.ic=@(x,n)[1+0.03*cos(2*pi*x(1,:));zeros(n-1,size(x,2))];
            if ap,state=mdemat.application.plasma.ApHermiteState(x,v);scheme=mdemat.application.plasma.ApDghsScheme(config=config);
            else,state=mdemat.application.plasma.HermiteState(x,v);scheme=mdemat.application.plasma.DghsScheme(config=config);end
        end
        function advance(scheme,state)
            scheme.preStep(state);scheme.step(state);scheme.postStep(state);
        end
        function continuation(test,ap)
            [state,scheme,config]=TestPlasmaPreparation.fixture(ap);
            scheme.initialize(state);TestPlasmaPreparation.advance(scheme,state);
            record=state.snapshot();clock=scheme.TDisc.snapshot();
            if ap
                recovered=mdemat.application.plasma.ApHermiteState.fromRecord(record);
                cold=mdemat.application.plasma.ApDghsScheme(config=config);
            else
                recovered=mdemat.application.plasma.HermiteState.fromRecord(record);
                cold=mdemat.application.plasma.DghsScheme(config=config);
            end
            cold.TDisc=mdemat.common.splitting.restoreIntegrator(clock);cold.prepare(recovered);
            TestPlasmaPreparation.advance(scheme,state);TestPlasmaPreparation.advance(cold,recovered);
            test.verifyEqual(recovered.Dofs,state.Dofs,AbsTol=3e-12);
            test.verifyEqual(recovered.Coefs,state.Coefs);
            test.verifyEqual(recovered.History,state.History,AbsTol=3e-12);
            test.verifyEqual(cold.TDisc.snapshot(),scheme.TDisc.snapshot());
        end
    end
end
function y=unexpectedInitial(varargin) %#ok<STOUT,INUSD>
error('mdemat:test:UnexpectedFreshInitialization','Preparation must not call a fresh initializer.');
end
