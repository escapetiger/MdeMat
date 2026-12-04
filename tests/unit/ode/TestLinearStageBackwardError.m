classdef TestLinearStageBackwardError < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixtures(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(mfilename('fullpath'))));
        end
    end
    methods (Test)
        function almostZeroModesUsePreCancellationDotProducts(test)
            % A symmetric negative-semidefinite operator with a highly scaled
            % null vector. Roundoff in its tiny mode is not a relative O(1)
            % defect in the original physical linear equation.
            tiny=3e-17;L=-[tiny,-1;-1,1/tiny];initial=[1;tiny];
            for scale=[1e-80,1,1e80]
                method=mdemat.common.ode.BeIntegrator();
                [u,r]=method.solve(struct('Mass',scale*eye(2),'Linear',scale*L),initial,[0,.03],dt=.03);
                test.verifyEqual(u,initial,RelTol=5e-15);test.verifyEqual(string(r.Status),"COMPLETED");
                residual=scale*u-scale*initial-.03*(scale*L*u);
                bound=abs(scale*eye(2))*abs(u)+abs(scale*initial)+.03*(abs(scale*L)*abs(u));
                test.verifyLessThan(norm(residual./bound),1e-13);
            end
        end
        function tinyUnitsStillRejectAFalseImplicitSolution(test)
            for scale=[1e-120,1,1e120]
                p=struct('Mass',scale,'Linear',-scale,'SolveStage',@(~,~,~,guess)guess);
                method=mdemat.common.ode.BeIntegrator();method.initialize(p,1e-100,0);before=method.snapshot();
                test.verifyError(@()method.advance(.1),'mdemat:ode:NonlinearStageFailed');
                test.verifyEqual(method.snapshot(),before);
            end
        end
        function finiteComplexUnitsAndSingleOutputOverridesRemainUsable(test)
            mass=complex(1.3e308,1.3e308);method=mdemat.common.ode.BeIntegrator();
            [u,r]=method.solve(struct('Mass',mass,'Linear',-.01*mass),1,[0,.1],dt=.1);
            test.verifyEqual(u,1/1.001,AbsTol=6e-15);test.verifyEqual(string(r.Status),"COMPLETED");
            legacy=SingleOutputRhsProbe();value=legacy.solve(struct('Linear',-1),1,[0,.1],dt=.1);
            test.verifyEqual(value,1/1.1,AbsTol=3e-15);test.verifyGreaterThan(legacy.Calls,0);
        end
    end
end
