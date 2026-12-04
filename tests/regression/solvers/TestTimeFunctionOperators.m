classdef TestTimeFunctionOperators < matlab.unittest.TestCase
    % Explicit time coefficients avoid Newton without guessing handle arity.
    methods (Test)
        function everyConcreteMethodAcceptsDeclaredConstantSource(test)
            catalog = mdemat.common.dae.structured.methodCatalog();
            catalog = catalog(isfinite([catalog.Order]) & [catalog.Family]~="split");
            for index = 1:numel(catalog)
                method = mdemat.common.dae.structured.createIntegrator(catalog(index).Name,.3);
                value = mdemat.common.dae.structured.integrateLinear(2,method,dt=.1, ...
                    source=struct('timeFunction',@(t)3+0*t));
                test.verifyEqual(value,2.9,'AbsTol',3e-12);
                test.verifyEmpty(method.SolveReports);
            end
        end

        function genuinelyTimeVaryingSourceUsesThePhysicalEpoch(test)
            names = ["heun","ssprk2","exrk4","imp","sdirk2","sdirk3","bdf3","ars222"];
            for name = names
                method = mdemat.common.dae.structured.createIntegrator(name,[2,2.4]);
                % u'=2t, u(2)=4 has u(t)=t^2. Every selected quadrature
                % integrates the linear forcing exactly (BDF3 has RK3 startup).
                value = mdemat.common.dae.structured.integrateLinear(4,method,dt=.1, ...
                    source=struct('timeFunction',@(t)2*t));
                test.verifyEqual(value,2.4^2,'AbsTol',4e-12);
                test.verifyEmpty(method.SolveReports);
            end
        end

        function stageTimeIsTheTargetAndNeverTheHistoryEpoch(test)
            method = mdemat.common.dae.structured.Sdirk2Integrator([2,3]);
            sampled = zeros(1,0);
            method.setTimeStep(dt=.1); method.update(0);
            value = method.step(S=struct('timeFunction',@source));
            expected = 2+.1*method.c;
            actual = unique(sampled);
            test.verifyEqual(actual(:),expected(:),'AbsTol',2e-15);
            test.verifyTrue(all(sampled>2));
            test.verifyEqual(value,2*.1+.1^2/2,'AbsTol',2e-15);
            test.verifyEmpty(method.SolveReports);
            function value = source(time)
                test.assertTrue(isscalar(time));
                sampled(end+1)=time;
                value=time;
            end
        end

        function timeOnlyLinearAndConstraintCoefficientsRemainLinear(test)
            method = mdemat.common.dae.structured.BeIntegrator([1,2]);
            method.setTimeStep(dt=.1); method.update(1);
            value = method.step(L=struct('timeFunction',@(t)t));
            test.verifyEqual(value,1/(1-.1*1.1),'AbsTol',3e-15);
            test.verifyEmpty(method.SolveReports);
            method = mdemat.common.dae.structured.BeIntegrator(1);
            method.setTimeStep(dt=.1); method.update([1;2;3;0]);
            value = method.step(M=speye(3),L=sparse(3,3),P=sparse(3,1), ...
                A=struct('timeFunction',@(t)[1+t,2,-1]), ...
                B=struct('timeFunction',@(t)2-t),C=struct('timeFunction',@(t)4+t));
            test.verifyEqual(value,[1;2;3;(4.1-[1.1,2,-1]*[1;2;3])/1.9],'AbsTol',2e-14);
            test.verifyEmpty(method.SolveReports);
        end

        function declaredAndUnknownTimeSourcesGiveTheSameImplicitTrajectory(test)
            names=["be","bdf2","bdf3","sdirk2","sdirk3"];
            linear=diag([-1,-2]); source=@(t)[cos(t)+sin(t);2*t+2*t^2];
            for name=names
                declared=mdemat.common.dae.structured.createIntegrator(name,.3);
                unknown=mdemat.common.dae.structured.createIntegrator(name,.3);
                declared.NonlinearTolerance=1e-13; unknown.NonlinearTolerance=1e-13;
                actual=mdemat.common.dae.structured.integrateLinear([1;2],declared,dt=.1,linear=linear, ...
                    source=struct('timeFunction',source));
                control=mdemat.common.dae.structured.integrateLinear([1;2],unknown,dt=.1,linear=linear, ...
                    source=@(~,t)source(t));
                test.verifyEqual(actual,control,'AbsTol',3e-11);
                test.verifyEmpty(declared.SolveReports);
                test.verifyNotEmpty(unknown.SolveReports);
            end
        end

        function unknownStateDependentSourceStillSolvesItsNonlinearEquation(test)
            method=mdemat.common.dae.structured.BeIntegrator(.1);
            method.NonlinearTolerance=1e-13;
            method.setTimeStep(dt=.1); method.update(1);
            value=method.step(S=@(u,t)u.^2+0*t);
            expected=(1-sqrt(.6))/.2;
            test.verifyEqual(value,expected,'AbsTol',2e-12);
            test.verifyLessThan(abs(value-.1*value^2-1),2e-13);
            test.verifyGreaterThan(abs(value-1.1),.02);
            test.verifyNotEmpty(method.SolveReports);
        end

        function malformedDeclarationsAndNonfiniteValuesAreRejected(test)
            invalid={struct(),struct('timeFunction',1), ...
                struct('timeFunction',@(t)t,'extra',0), ...
                repmat(struct('timeFunction',@(t)t),1,2), ...
                repmat(struct('timeFunction',@(t)t),0,1)};
            for index=1:numel(invalid)
                method=mdemat.common.dae.structured.BeIntegrator(1);
                method.setTimeStep(dt=.1); method.update(1);
                test.verifyError(@()method.step(S=invalid{index}),'mdemat:ode:InvalidTimeFunction');
            end
            method=mdemat.common.dae.structured.BeIntegrator(1);
            method.setTimeStep(dt=.1);method.update(1);
            test.verifyEqual(method.step(S=[]),1);
            for callback={@(t)NaN,@(t)[],@(t)'text'}
                method=mdemat.common.dae.structured.BeIntegrator(1);
                method.setTimeStep(dt=.1); method.update(1);
                test.verifyError(@()method.step(S=struct('timeFunction',callback{1})), ...
                    'mdemat:ode:InvalidTimeFunctionValue');
            end
        end
    end
end
