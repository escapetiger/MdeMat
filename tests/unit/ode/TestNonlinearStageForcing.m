classdef TestNonlinearStageForcing < matlab.unittest.TestCase
    methods (Test)
        function innerBudgetUsesTheFrozenScaledOuterUnits(test)
            initial=[1;2];dt=.1;
            exact=2*initial./(1+sqrt(1+4*dt*initial));
            for units=[1e-120,1,1e120]
                for tolerance=[1e-11,1e-12]
                    method=mdemat.common.ode.BeIntegrator();
                    problem=struct('Mass',units*eye(2), ...
                        'Rhs',@(~,u)-units*u.^2,'NonlinearTolerance',tolerance);
                    method.initialize(problem,initial,0);
                    [value,info]=method.advance(dt);
                    stage=info.InnerReport.StageReports{1};stats=stage.NonlinearStatistics;
                    test.verifyEqual(value,exact,RelTol=3*tolerance);
                    test.verifyEqual(stats.forcing.absoluteTolerance,.1*tolerance);
                    test.verifyEqual(stats.residualScale,stage.ResidualScale);
                    test.verifyLessThanOrEqual(stage.ScaledResidualNorm,tolerance);
                    test.verifyEqual(stage.ScaledTolerance,tolerance);
                    % Independent physical residual of backward Euler. A
                    % physical-unit change must not change its certificate.
                    physical=units*value-units*initial+dt*units*value.^2;
                    frozen=abs(units*initial);
                    test.verifyLessThanOrEqual(norm(physical./frozen),tolerance);
                    test.verifyEqual(method.Time,dt);
                end
            end
        end

        function inaccurateNonlinearStageIsStillRejectedWithoutCommit(test)
            method=mdemat.common.ode.BeIntegrator();
            problem=struct('Rhs',@(~,u)-u.^2, ...
                'SolveStage',@(~,~,~,guess)guess,'NonlinearTolerance',1e-11);
            method.initialize(problem,[1;2],0);before=method.snapshot();
            test.verifyError(@()method.advance(.1),'mdemat:ode:NonlinearStageFailed');
            test.verifyEqual(method.snapshot(),before);
        end
    end
end
