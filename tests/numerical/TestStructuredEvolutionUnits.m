classdef TestStructuredEvolutionUnits < matlab.unittest.TestCase
    % Equation units, multiplier units and accepted transfer-history contracts.
    methods (Test)
        function finiteComplexRowsNearRealmaxRetainARepresentableUnit(test)
            coefficient=complex(1.3e308,1.3e308);
            method=mdemat.common.dae.structured.BeIntegrator(.1);
            method.NonlinearTolerance=1e-13;
            method.setTimeStep(dt=.1); method.update(1);
            value=method.step(M=coefficient,F=@(u)-(.01*coefficient)*u);
            test.verifyEqual(value,1/1.001,AbsTol=3e-12);
            test.verifyTrue(all(isfinite(method.SolveReports{end}.ResidualScale)));
        end

        function scalarZeroLinearOperatorRemainsEquivalentToOmission(test)
            first=mdemat.common.dae.structured.BeIntegrator(.1);
            second=mdemat.common.dae.structured.BeIntegrator(.1);
            first.setTimeStep(dt=.1);second.setTimeStep(dt=.1);
            first.update([1;2]);second.update([1;2]);
            actual=first.step(M=eye(2),L=0,F=@(u)-u);
            reference=second.step(M=eye(2),F=@(u)-u);
            test.verifyEqual(actual,[1;2]/1.1,AbsTol=3e-12);
            test.verifyEqual(actual,reference,AbsTol=3e-12);
        end

        function backwardEulerUsesEquationUnitsRatherThanAnAbsoluteFloor(test)
            lower=0; upper=1;
            for iteration=1:64
                middle=(lower+upper)/2;
                if middle+.1*middle^3>1, upper=middle; else, lower=middle; end
            end
            reference=(lower+upper)/2;
            for scale=[1e-120,1,1e120]
                method=mdemat.common.dae.structured.BeIntegrator(.1);
                method.NonlinearTolerance=1e-13;
                method.setTimeStep(dt=.1); method.update(1);
                value=method.step(M=scale,F=@(u)-scale*u.^3);
                test.verifyEqual(value,reference,AbsTol=3e-12);
                report=method.SolveReports{end};
                test.verifyTrue(report.Converged);
                test.verifyLessThanOrEqual(report.ScaledResidualNorm,report.ScaledTolerance);
                test.verifyLessThanOrEqual(report.ResidualNorm,report.Tolerance);
                test.verifyEqual(report.NonlinearStatistics.residualScale,report.ResidualScale);
            end
        end

        function implicitFamiliesAndAcceptedHistoriesAreUnitInvariant(test)
            factories={@mdemat.common.dae.structured.BeIntegrator,@mdemat.common.dae.structured.ImpIntegrator, ...
                @mdemat.common.dae.structured.Sdirk2Integrator,@mdemat.common.dae.structured.Sdirk3Integrator, ...
                @mdemat.common.dae.structured.Esdirk3Integrator,@mdemat.common.dae.structured.Bdf2Integrator, ...
                @mdemat.common.dae.structured.Bdf3Integrator,@mdemat.common.dae.structured.Ars111Integrator, ...
                @mdemat.common.dae.structured.Ars222Integrator,@mdemat.common.dae.structured.Ars443Integrator};
            for index=1:numel(factories)
                control=evolve(factories{index},1);
                for scale=[1e-120,1e120]
                    actual=evolve(factories{index},scale);
                    test.verifyEqual(actual.values,control.values,AbsTol=5e-11);
                    test.verifyEqual(actual.time,control.time);
                    test.verifyEqual(actual.accepted,control.accepted);
                    test.verifyEqual(actual.history,control.history,AbsTol=5e-11);
                end
            end
        end

        function differentialAndAlgebraicRowsHaveIndependentUnits(test)
            factories={@mdemat.common.dae.structured.BeIntegrator,@mdemat.common.dae.structured.ImpIntegrator, ...
                @mdemat.common.dae.structured.Exrk4Integrator};
            physical=[1/1.1,(1-.05)/(1+.05),1-.1+.1^2/2-.1^3/6+.1^4/24];
            for index=1:numel(factories)
                for units=[1e-120,1,1e120;1e120,1,1e-120]
                    method=factories{index}(.1);
                    method.NonlinearTolerance=1e-13;
                    method.setTimeStep(dt=.1); method.update([1;1]);
                    value=method.step(M=units(1),L=-units(1), ...
                        A=-units(2),B=@(state)units(2)*state(end)^2,C=0);
                    test.verifyEqual(value,[physical(index);physical(index)^(1/3)],AbsTol=4e-11);
                    test.verifyLessThan(abs(value(2)^3-value(1)),3e-12);
                end
            end
        end

        function transferMetricUsesAlreadyEvaluatedMassWithoutNewEpochs(test)
            for scale=[1e-120,1,1e120]
                calls=zeros(0,2);
                method=mdemat.common.dae.structured.BeIntegrator(.1);
                method.NonlinearTolerance=1e-13;
                method.setTimeStep(dt=.1); method.update(1);
                value=method.step(M=mdemat.custom.sldg.transferEquation(@transfer),F=@(u)-scale*u.^3);
                test.verifyLessThan(abs(value+.1*value^3-1.2),3e-12);
                test.verifyEqual(calls,[.1,.1;.1,0]);
            end
            function [lift,mass]=transfer(to,from)
                calls(end+1,:)=[to,from];
                lift=2*scale*(to-from); mass=scale;
            end
        end

        function anInitiallyUnscaledRowCannotHideInconsistency(test)
            method=mdemat.common.dae.structured.BeIntegrator(.1);
            method.setTimeStep(dt=.1); method.update([0;0]);
            % u1=.1 and 1e-20*u1=0 have no common solution.
            test.verifyError(@()method.step(M=diag([1,0]), ...
                F=@(u)[1;1e-20*u(1)]),'mdemat:ode:NonlinearStageFailed');
        end
    end
end

function record=evolve(factory,scale)
method=factory(.3); method.NonlinearTolerance=1e-13;
value=1; values=zeros(1,3);
for step=1:3
    method.setTimeStep(dt=.1); method.update(value);
    value=method.step(M=scale,L=@(u)-scale*u.^2);
    method.advance(); values(step)=value;
end
record=struct('values',values,'time',method.Time,'accepted',method.AcceptedStepSizes, ...
    'history',{method.U0});
end
