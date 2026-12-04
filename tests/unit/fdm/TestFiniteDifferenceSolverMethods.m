classdef TestFiniteDifferenceSolverMethods < matlab.unittest.TestCase
    methods (Test)
        function actualPoissonFactoryStageChangesThePhysicalSolve(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],8);x=grid.Vertices{1}(:);b=zeroBoundary();
            normal=mdemat.application.elliptic.FiniteDifferencePoissonSolver(grid);
            variant=ScaledFiniteDifferencePoissonProbe(grid);
            u=normal.solve(2*ones(9,1),b);[v,r]=variant.solve(2*ones(9,1),b);
            test.verifyEqual(u.Values,x.*(1-x),AbsTol=2e-13);
            test.verifyEqual(v.Values,.5*u.Values,AbsTol=2e-13);
            test.verifyEqual(r.SpatialMethod.Parameters.Scale,2);
            test.verifyClass(variant.SpatialOperator,'ScaledLaplacianProbe');
            test.verifyEqual(variant.Status,"COMPLETED");
        end
        function nonlinearReactionStagesReachTheKnownSolution(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],8);x=grid.Vertices{1}(:);u=x.*(1-x);
            method=ScaledFiniteDifferenceReactionProbe(grid);
            [result,report]=method.solve(2+2*u.^3,@(v)v.^3,@(v)3*v.^2,zeroBoundary());
            test.verifyTrue(report.Converged);test.verifyEqual(result.Values,u,AbsTol=2e-11);
        end
        function actualSpatialObjectIsRetainedAndForeignGridRejected(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],8);operator=ScaledLaplacianProbe(grid);
            method=mdemat.application.elliptic.FiniteDifferencePoissonSolver(grid,operator=operator);
            method.solve(ones(9,1),zeroBoundary());test.verifyTrue(method.SpatialOperator==operator);
            test.verifyEqual(operator.StencilCalls,1);method.solve(ones(9,1),zeroBoundary());
            test.verifyEqual(operator.StencilCalls,1);
            foreign=mdemat.common.fdm.LaplacianOperator(mdemat.data.mesh.Grid.uniform([0,2],8));
            bad=mdemat.application.elliptic.FiniteDifferencePoissonSolver(grid,operator=foreign);
            test.verifyError(@()bad.solve(ones(9,1),zeroBoundary()),'mdemat:fdm:SpatialMethod');
            test.verifyEmpty(fieldnames(bad.Solution));test.verifyEqual(bad.Status,"FAILED");
        end
        function heatStopUsesTheActualAcceptedClockAndState(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],8);integrator=mdemat.common.ode.BeIntegrator();
            method=mdemat.application.parabolic.FiniteDifferenceHeatSolver(grid);
            [solution,report]=method.solve(zeros(9,1),.2,zeroBoundary(),forcing=2*ones(9,1), ...
                dt=.1,integrator=integrator,maxAcceptedSteps=1);
            test.verifyEqual(solution.Time,.1);test.verifyEqual(method.Time,integrator.Time);
            test.verifyEqual(report.FinalTime,.1);test.verifyEqual(report.Execution.Status,'PARTIAL');
            test.verifyFalse(report.Converged);test.verifyEqual(method.Status,"PARTIAL");
            test.verifyEqual(solution.Values(2:end-1),integrator.State);
            method.reset();test.verifyEmpty(method.Time);test.verifyEmpty(method.ReducedState);
        end
        function insufficientStencilNodesAreRejectedBeforeReactionEvaluation(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],1);
            method=mdemat.application.elliptic.FiniteDifferenceReactionDiffusionSolver(grid);
            % A second derivative still requires at least three axis samples.
            % Boundary values do not supply the missing stencil locations.
            test.verifyError(@()method.solve(ones(2,1),@unused,@unused,zeroBoundary()), ...
                'mdemat:fdm:DerivativeOrder');
            function value=unused(~)
                error('mdemat:test:UnexpectedReaction','No unknown interior field remains.');
                value=[]; %#ok<UNRCH>
            end
        end
    end
end
function boundaries=zeroBoundary()
boundaries=struct('Axis',{1,1},'Side',{"lower","upper"},'Alpha',{1,1},'Beta',{0,0},'Values',{0,0});
end
