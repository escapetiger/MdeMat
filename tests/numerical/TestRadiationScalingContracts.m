classdef TestRadiationScalingContracts < matlab.unittest.TestCase
    % Structural zero terms, dimensionless scales and representability limits.
    methods (Test)
        function constantEquilibriumSurvivesSmallUnitAndLargeEpsilon(test)
            for epsilon=[.5,1,2]
                [space,velocity]=spaces('mixed');
                config=baseConfig(epsilon);config.decomposition='partial';
                problem=mdemat.application.radiation.problem(space,velocity,1,.04,.01,config=config);
                [result,scheme]=mdemat.application.radiation.solve(problem);
                test.verifyEqual(result.state.distribution(0,[-1,1]),ones(2,2),'AbsTol',2e-12);
                test.verifyTrue(allfinite(scheme.Pattern.scaling));
                test.verifyEqual(scheme.Pattern.scaling(:,1),[1;epsilon^2;epsilon^2],'AbsTol',2e-15);
                % Macro self-transport and density scattering are absent.
                test.verifyEqual(scheme.Pattern.scaling(1,2),0);
                test.verifyEqual(scheme.Pattern.scaling(1,5),0);
                test.verifyEqual(result.diagnostics.mass,2*ones(size(result.diagnostics.mass)),'AbsTol',3e-12);
                test.verifyEqual(result.times(end),.04,'AbsTol',2e-15);
            end
        end

        function epsilonTwoMatchesExactHomogeneousCollisionDecay(test)
            [space,velocity]=spaces('mixed');epsilon=2;sigma=.7;final=.2;
            config=baseConfig(epsilon);config.scattering=sigma;config.decomposition='partial';
            initial=@(x,v,t)1+.2*v(1,:)+0*x(1,:)+0*t;
            problem=mdemat.application.radiation.problem(space,velocity,initial,final,.01,config=config);
            result=mdemat.application.radiation.solve(problem);
            % epsilon*f_t=sigma/epsilon*(mean(f)-f), v=+-1.
            expected=1+.2*[-1,1]*exp(-sigma*final/epsilon^2);
            test.verifyEqual(result.state.distribution(0,[-1,1]),repmat(expected,2,1),'AbsTol',2e-10);
            test.verifyEqual(result.diagnostics.mass,2*ones(size(result.diagnostics.mass)),'AbsTol',3e-12);
        end

        function invalidPublicScaleParametersAreRejectedAtTheirKeys(test)
            for name={'epsilon','timeScale','scatteringScale','absorptionScale'}
                for value={NaN,Inf,-Inf,1+1i}
                    config=baseConfig(1);config.(name{1})=value{1};
                    failure=caught(@()mdemat.application.radiation.MmDgScheme(config=config));
                    test.verifyEqual(failure.identifier,'mdemat:tools:environment:Config:InvalidValue');
                    test.verifyTrue(contains(failure.message,name{1}));
                end
            end
        end

        function realActiveOverflowAndUnrepresentableMassHaveDistinctErrors(test)
            [space,velocity]=spaces('micro');
            config=baseConfig(2);config.nu=0;config.timeScale=0;
            config.scatteringScale=2000;config.absorptionScale=0;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            state=mdemat.application.radiation.MacroMicroState(space,velocity);
            test.verifyError(@()scheme.initialize(state),'mdemat:radiation:UnrepresentableScaling');
            config.timeScale=2000;config.scatteringScale=0;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            test.verifyError(@()scheme.initialize(state.copy()),'mdemat:radiation:UnrepresentableMassScaling');
            config=baseConfig(realmin);config.nu=0;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            test.verifyError(@()scheme.initialize(state.copy()),'mdemat:radiation:UnrepresentableMassScaling');
        end

        function existingNonmassUnderflowRemainsAnExplicitZero(test)
            [space,velocity]=spaces('micro');config=baseConfig(.5);config.nu=0;
            config.timeScale=-realmax;config.scatteringScale=realmax;config.absorptionScale=0;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            state=mdemat.application.radiation.MacroMicroState(space,velocity);
            scheme.initialize(state);
            test.verifyTrue(allfinite(scheme.Pattern.scaling));
            test.verifyEqual(scheme.Pattern.scaling(:,1),ones(2,1));
            test.verifyEqual(scheme.Pattern.scaling(:,4),zeros(2,1));
        end

        function infinitePositiveNormalizedRangeIsNotStructuralAbsence(test)
            [space,velocity]=spaces('micro');config=baseConfig(1);config.nu=0;
            config.timeScale=realmax;config.scatteringScale=-realmax;config.absorptionScale=0;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            state=mdemat.application.radiation.MacroMicroState(space,velocity);
            scheme.initialize(state);
            % The finite time/scattering exponents differ beyond double
            % range, but unit epsilon still makes every active scale1.
            test.verifyEqual(scheme.Pattern.scaling(:,1),ones(2,1));
            test.verifyTrue(allfinite(scheme.Pattern.scaling));
            config.epsilon=2;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            test.verifyError(@()scheme.initialize(state.copy()),'mdemat:radiation:UnrepresentableMassScaling');
        end
    end
end

function config=baseConfig(epsilon)
config=struct('nDims',1,'nu',1,'nv',2,'E',.5,'vDimReduction','topology', ...
    'epsilon',epsilon,'decomposition','','timeScale',1,'scatteringScale',-1, ...
    'absorptionScale',1,'scattering',.7,'absorption',[],'source',[],'ic',1, ...
    'bc',[],'xBasisOrder',1,'xBasisType','modal','xBasisPattern','P', ...
    'tOdeIntName','sdirk3','tFinal',.04,'dt',.01,'cfl',[],'verbose',0);
end

function [space,velocity]=spaces(kind)
mesh=mdemat.data.mesh.Grid.uniform([0,1],2);
space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(1, 0,pattern='P'));
macro=mdemat.common.spm.angularSpace(1,1,reduction='topology');
micro=mdemat.custom.kinetic.angularSamples(1,2,reduction='topology');
if strcmp(kind,'micro'),macro=[];end
velocity=mdemat.custom.kinetic.WeightedSumSpace(macro,micro);
end

function failure=caught(callback)
failure=MException('mdemat:test:ExpectedFailure','Expected configuration error was not raised.');
try,callback();catch exception,failure=exception;end
end
