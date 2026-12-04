classdef TestSolverPolicyRepairs < matlab.unittest.TestCase
    %TESTSOLVERPOLICYREPAIRS Independent equation and linear-system contracts.
    methods (Test)
        function everyPoissonEntryRejectsRelativePeriodicIncompatibility(testCase)
            space = TestSolverPolicyRepairs.space(1,3,3,false);
            constructors = {@mdemat.application.elliptic.LdgScheme,@mdemat.application.elliptic.PdgScheme};
            for amplitude = [1,1e-120]
                problem = mdemat.application.elliptic.poissonProblem(amplitude);
                for method = ["ldg","pdg"]
                    testCase.verifyError(@()mdemat.application.elliptic.solvePoisson(problem,space,method=method), ...
                        'mdemat:elliptic:IncompatiblePeriodicForce');
                end
                for index = 1:numel(constructors)
                    scheme = constructors{index}(config=struct('force',amplitude));
                    state = mdemat.custom.execution.SpatialState(space);
                    testCase.verifyError(@()scheme.initialize(state),'mdemat:elliptic:IncompatiblePeriodicForce');
                end
            end
        end

        function classAndFunctionUseTheSamePhysicalPeriodicGauge(testCase)
            mesh = mdemat.data.mesh.Grid({[0,.08,.31,.72,1]});
            element = mdemat.common.fem.orthotopeExpansion(1, 4, representation="nodal");
            space = mdemat.common.fem.Space(mesh,element);
            force = @(x)-2+12*x(1,:)-12*x(1,:).^2;
            exact = @(x)x(1,:).^2.*(1-x(1,:)).^2-1/30;
            gradient = @(x)2*x(1,:)-6*x(1,:).^2+4*x(1,:).^3;
            constructors = {@mdemat.application.elliptic.LdgScheme,@mdemat.application.elliptic.PdgScheme};
            methods = ["ldg","pdg"];
            problem = mdemat.application.elliptic.poissonProblem(force);
            for index = 1:numel(constructors)
                scheme = constructors{index}(config=struct('force',force));
                state = mdemat.custom.execution.SpatialState(space);
                scheme.initialize(state); scheme.step(state);
                pure = mdemat.application.elliptic.solvePoisson(problem,space,method=methods(index));
                testCase.verifyEqual(space.eval(element.Volume.Nodes,state.Dofs.U),space.feval(exact,element.Volume.Nodes),'AbsTol',3e-10);
                % Storage representation is independent of the physical field.
                testCase.verifyEqual(full(state.Dofs.U),full(pure.U),'AbsTol',3e-10);
                testCase.verifyEqual(space.integrationWeights().'*state.Dofs.U,0,'AbsTol',2e-12);
                if isfield(state.Dofs,'Q')
                    testCase.verifyEqual(space.eval(element.Volume.Nodes,state.Dofs.Q),space.feval(gradient,element.Volume.Nodes),'AbsTol',3e-10);
                end
            end
        end

        function ldgSchurMatchesOriginalFullMixedSystemAndAllGradients(testCase)
            space = TestSolverPolicyRepairs.space(2,2,3,false);
            exact = @(x)x(1,:).^2+2*x(2,:).^2+3*x(1,:)-4*x(2,:)+.5;
            gradient = @(x)[2*x(1,:)+3;4*x(2,:)-4];
            scheme = mdemat.application.elliptic.LdgScheme(config=struct('force',-6,'bc',exact));
            state = mdemat.custom.execution.SpatialState(space);
            scheme.initialize(state);
            expected = scheme.A\scheme.b;
            matrix = scheme.A; rhs = scheme.b;
            scheme.step(state);
            actual = [state.Dofs.U;state.Dofs.Q(:)];
            testCase.verifyEqual(actual,expected,'AbsTol',3e-10);
            testCase.verifyEqual(scheme.A,matrix); testCase.verifyEqual(scheme.b,rhs);
            testCase.verifyLessThan(norm(matrix*actual-rhs)/norm(rhs),1e-10);
            testCase.verifyEqual(space.eval(space.Element.Volume.Nodes,state.Dofs.Q), ...
                space.feval(gradient,space.Element.Volume.Nodes),'AbsTol',3e-10);
            testCase.verifyEqual(scheme.LastSolveReport.Branch,'ldg-schur');
            testCase.verifyEqual(scheme.LastSolveReport.SolvedSystemSize,space.NGlobalDofs);
            testCase.verifyEqual(scheme.LastSolveReport.MixedSystemSize,3*space.NGlobalDofs);
            testCase.verifyTrue(scheme.LastSolveReport.Converged);
            testCase.verifyEqual(scheme.LastSolveReport.ResidualNorm,norm(matrix*actual-rhs),'AbsTol',1e-14);
        end

        function componentScalingKeepsExtremeComplexPeriodicCompatibility(testCase)
            space = TestSolverPolicyRepairs.space(1,2,1,false);
            z = complex(1.6e308,1.6e308);
            testCase.verifyTrue(isfinite(real(z)) && isfinite(imag(z)));
            testCase.verifyTrue(isinf(abs(z)));
            valid = mdemat.application.elliptic.internal.periodicCompatibility(space,[z;-z],1e-10);
            testCase.verifyEqual(valid.ScaledIntegral,0);
            testCase.verifyTrue(isfinite(valid.ScaledScale));
            testCase.verifyGreaterThan(valid.ScaledScale,0);
            testCase.verifyEqual(valid.Integral,0);
            testCase.verifyError(@()mdemat.application.elliptic.internal.periodicCompatibility(space,[z;z],1e-10), ...
                'mdemat:elliptic:IncompatiblePeriodicForce');
            zero = mdemat.application.elliptic.internal.periodicCompatibility(space,zeros(2,1),0);
            testCase.verifyEqual(zero.ScaledIntegral,0); testCase.verifyEqual(zero.ScaledScale,0);
        end

        function callerSuppliedNonidentityAuxiliaryBlockRetainsFullSolve(testCase)
            space = TestSolverPolicyRepairs.space(2,1,2,false);
            count = 3*space.NGlobalDofs;
            expected = (1:count).'/count;
            scheme = mdemat.application.elliptic.LdgScheme(config=struct('bc',0));
            scheme.A = spdiags((2:count+1).',0,count,count);
            scheme.b = scheme.A*expected;
            state = mdemat.custom.execution.SpatialState(space);
            scheme.step(state);
            testCase.verifyEqual([state.Dofs.U;state.Dofs.Q(:)],expected,'AbsTol',2e-14);
            testCase.verifyEqual(scheme.LastSolveReport.Branch,'ldg-full-mixed');
            testCase.verifyEqual(scheme.LastSolveReport.SolvedSystemSize,count);
        end

        function periodicSchurRetainsCallerSuppliedGaugeAuxiliaryCoupling(testCase)
            space = TestSolverPolicyRepairs.space(1,1,2,false);
            ng = space.NGlobalDofs; count = 2*ng+1;
            scheme = mdemat.application.elliptic.LdgScheme();
            matrix = speye(count); matrix(1:ng,1:ng) = 2*speye(ng);
            matrix(end,end) = 3; matrix(1,ng+1) = .3;
            matrix(ng+1,end) = .1; matrix(end,ng+2) = -.2;
            matrix(end,1) = .4; matrix(2,end) = -.1;
            expected = (1:count).'/count;
            scheme.A = matrix; scheme.b = matrix*expected;
            state = mdemat.custom.execution.SpatialState(space); scheme.step(state);
            full = matrix\scheme.b;
            testCase.verifyEqual([state.Dofs.U;state.Dofs.Q(:)],full(1:end-1),'AbsTol',2e-14);
            testCase.verifyEqual(scheme.LastSolveReport.Branch,'ldg-schur');
            testCase.verifyEqual(scheme.LastSolveReport.SolvedSystemSize,ng+1);
            testCase.verifyLessThan(scheme.LastSolveReport.ResidualNorm,2e-14);
        end

        function largeFiniteMixedRhsCannotHideAnInaccurateSolve(testCase)
            space = TestSolverPolicyRepairs.space(1,1,2,false);
            count = 2*space.NGlobalDofs;
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(mfilename('fullpath'))));
            for rhs = {1e308*ones(count,1),complex(1.6e308*ones(count,1),1.6e308*ones(count,1))}
                scheme = mdemat.application.elliptic.LdgScheme(config=struct('bc',0));
                scheme.A = 2*speye(count); scheme.b = rhs{1};
                state = mdemat.custom.execution.SpatialState(space);
                scheme.step(state);
                testCase.verifyTrue(all(isfinite(state.Dofs.U),'all'));
                testCase.verifyEqual(scheme.LastSolveReport.RelativeResidual,0);
                scheme.Solver = PerturbedSolveProbe();
                testCase.verifyError(@()scheme.step(state),'mdemat:elliptic:MixedResidualFailed');
            end
        end

        function diffusionRejectsNoncoerciveDataInClassAndProblem(testCase)
            space = TestSolverPolicyRepairs.space(2,1,2,false);
            invalid = {0,-1,diag([1,-1]),[1,3;0,1]};
            for index = 1:numel(invalid)
                value = invalid{index};
                testCase.verifyError(@()mdemat.application.parabolic.diffusionProblem(value,1),'mdemat:parabolic:InvalidDiffusivity');
                scheme = mdemat.application.parabolic.LdgScheme(config=struct('diffusion',value,'ic',1,'dt',.01,'tFinal',.02));
                state = mdemat.custom.execution.SpatialState(space);
                testCase.verifyError(@()scheme.initialize(state),'mdemat:parabolic:InvalidDiffusivity');
            end
            % The skew part is permitted: its symmetric part is positive.
            tensor = [2,1;-1,3];
            problem = mdemat.application.parabolic.diffusionProblem(tensor,1,boundaryType="dirichlet",boundaryValue=1);
            [pure,~] = mdemat.application.parabolic.solveDiffusion(problem,space,mdemat.common.dae.structured.Sdirk2Integrator(.002),dt=.001);
            for boundary = {1,@(x)ones(1,size(x,2)),@(x,t)ones(1,size(x,2))+0*t}
                scheme = mdemat.application.parabolic.LdgScheme(config=struct('diffusion',tensor,'ic',1,'bc',boundary{1},'dt',.001,'tFinal',.002));
                state = mdemat.custom.execution.SpatialState(space);
                mdemat.custom.execution.compute(scheme,state);
                testCase.verifyEqual(state.Dofs.U,pure.U,'AbsTol',3e-12);
                testCase.verifyEqual(space.eval(space.Element.Volume.Nodes,state.Dofs.U),ones(space.NGlobalDofs,1),'AbsTol',3e-12);
            end
        end

        function fixedStepWinsAndTransportScaleTracksSpeedAndDegree(testCase)
            one = TestSolverPolicyRepairs.advectionPolicy(1,2,[],.5,false);
            faster = TestSolverPolicyRepairs.advectionPolicy(4,2,[],.5,false);
            higher = TestSolverPolicyRepairs.advectionPolicy(1,3,[],.5,false);
            fixed = TestSolverPolicyRepairs.advectionPolicy(4,3,.037,[],false);
            testCase.verifyEqual(one.RequestedIncrement/faster.RequestedIncrement,4,'RelTol',2e-14);
            testCase.verifyEqual(one.RequestedIncrement/higher.RequestedIncrement,5/3,'RelTol',2e-14);
            testCase.verifyEqual(fixed.RequestedIncrement,.037);
            testCase.verifyEqual(fixed.Formula,'explicit dt');
            sl = TestSolverPolicyRepairs.advectionPolicy(1,2,[],.5,true);
            slHigher = TestSolverPolicyRepairs.advectionPolicy(1,3,[],.5,true);
            testCase.verifyEqual(sl.RequestedIncrement,slHigher.RequestedIncrement);
            testCase.verifyFalse(sl.StabilityCertified);
        end

        function diffusionScaleTracksTensorAndPolynomialDegree(testCase)
            one = TestSolverPolicyRepairs.diffusionPolicy(1,2,[],.5);
            faster = TestSolverPolicyRepairs.diffusionPolicy(7,2,[],.5);
            higher = TestSolverPolicyRepairs.diffusionPolicy(1,3,[],.5);
            fixed = TestSolverPolicyRepairs.diffusionPolicy(7,3,.037,[]);
            testCase.verifyEqual(one.RequestedIncrement/faster.RequestedIncrement,7,'RelTol',2e-14);
            testCase.verifyEqual(one.RequestedIncrement/higher.RequestedIncrement,(5/3)^4,'RelTol',2e-14);
            testCase.verifyEqual(fixed.RequestedIncrement,.037);
            testCase.verifyEqual(fixed.Formula,'explicit dt');
            testCase.verifyFalse(one.StabilityCertified);
        end

        function tinyPhysicalIntervalRetainsFiniteDisplacementInflow(testCase)
            space = TestSolverPolicyRepairs.space(1,1,3,true);
            scheme = mdemat.application.hyperbolic.SldgScheme(config=struct('advection',2e8, ...
                'ic',1,'bc',1,'dt',1e-9,'tFinal',1e-9,'tOdeIntName','be'));
            state = mdemat.custom.execution.SpatialState(space);
            result = mdemat.custom.execution.compute(scheme,state);
            testCase.verifyTrue(result.execution.completed);
            testCase.verifyEqual(result.execution.steps,1);
            testCase.verifyEqual(space.eval(space.Element.Volume.Nodes,state.Dofs.U), ...
                ones(space.NGlobalDofs,1),'AbsTol',3e-12);
        end
    end

    methods (Static,Access=private)
        function space = space(dimensions,cells,order,~)
            mesh = mdemat.data.mesh.Grid.uniform(repmat([0,1],1,dimensions),cells*ones(1,dimensions));
            element = mdemat.common.fem.orthotopeExpansion(dimensions, order-1, representation="nodal");
            space = mdemat.common.fem.Space(mesh,element);
        end

        function policy = advectionPolicy(speed,order,dt,cfl,semiLagrangian)
            config = struct('advection',speed,'ic',1,'dt',dt,'cfl',cfl,'tFinal',10,'xBasisOrder',order);
            if semiLagrangian
                scheme = mdemat.application.hyperbolic.SldgScheme(config=config);
            else
                scheme = mdemat.application.hyperbolic.UwdgScheme(config=config);
            end
            state = mdemat.custom.execution.SpatialState(TestSolverPolicyRepairs.space(1,4,order,semiLagrangian));
            scheme.initialize(state); scheme.preStep(state); policy = scheme.Derived.timeStepPolicy;
        end

        function policy = diffusionPolicy(diffusivity,order,dt,cfl)
            config = struct('diffusion',diffusivity,'ic',1,'dt',dt,'cfl',cfl,'tFinal',10,'xBasisOrder',order);
            scheme = mdemat.application.parabolic.LdgScheme(config=config);
            state = mdemat.custom.execution.SpatialState(TestSolverPolicyRepairs.space(1,4,order,false));
            scheme.initialize(state); scheme.preStep(state); policy = scheme.Derived.timeStepPolicy;
        end
    end
end
