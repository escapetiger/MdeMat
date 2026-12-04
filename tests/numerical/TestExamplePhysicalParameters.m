classdef TestExamplePhysicalParameters < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % Physical controls must enter the actual equation and its references.
    properties (TestParameter)
        MeshType={"structured","unstructured"}
    end
    methods (TestClassSetup)
        function enableRealExamples(test)
            root=mdemat.utils.environment.toolboxRoot();
            for folder=["", "ode", "parabolic"]
                test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples',folder)));
            end
        end
    end
    methods (Test)
        function protheroLambdaChangesRkStagesAndRetainsTheExactProblem(test)
            lambda=-500;
            args=namedargs2cell(exampleTestOptions("protheroRobinsonExample",struct( ...
                'methods',"Exrk4",'lambda',lambda)));
            result=protheroRobinsonExample(args{:});
            test.verifyEqual(result.Details.lambda,lambda);
            test.verifyEqual(result.Details.ResearchStudy.Lambda,lambda);
            times=result.Details.times{1};actual=result.Details.solutions{1};
            expected=rk4Trajectory(@(u,t)lambda*(u-exp(-t))-exp(-t),1,times);
            test.verifyEqual(actual,expected,'AbsTol',3e-13);
            reference=exp(-times);
            test.verifyEqual(result.Details.referenceValues{1},reference,'AbsTol',3e-15);
            test.verifyEqual(result.Tables.FinalError.AbsoluteError,abs(actual(end)-reference(end)),'AbsTol',3e-15);
        end
        function convergenceLambdaChangesTheActualRefinementErrors(test)
            lambda=-120;
            args=namedargs2cell(exampleTestOptions("protheroRobinsonConvergenceStudy",struct( ...
                'methods',"Exrk4",'lambda',lambda)));
            result=protheroRobinsonConvergenceStudy(args{:});
            test.verifyEqual(result.Details.lambda,lambda);
            test.verifyEqual(result.Details.ResearchStudy.Lambda,lambda);
            keys=fieldnames(result.Tables);test.assertNumElements(keys,1);
            accuracy=result.Tables.(keys{1});T=result.Details.finalTime;
            for level=1:height(accuracy)
                h=accuracy.TimeStep(level);times=min((0:ceil(T/h))*h,T);
                expected=rk4Trajectory(@(u,t)lambda*(u-exp(-t))-exp(-t),1,times);
                test.verifyEqual(accuracy.AbsoluteError(level),abs(expected(end)-exp(-times(end))),'AbsTol',3e-13);
            end
        end
        function heatDiffusivityUpdatesBothOperatorsReferencesAndActualStages(test,MeshType)
            alpha=2.5;
            args=namedargs2cell(exampleTestOptions("heatEquationExample",struct( ...
                'methods',"Exrk4",'diffusivity',1,'meshType',MeshType,'meshSeed',11)));
            baseline=heatEquationExample(args{:});
            args=namedargs2cell(exampleTestOptions("heatEquationExample",struct( ...
                'methods',"Exrk4",'diffusivity',alpha,'meshType',MeshType,'meshSeed',11)));
            result=heatEquationExample(args{:});
            test.verifyEqual(result.Details.diffusivity,alpha);
            test.verifyEqual(result.Details.ResearchStudy.Diffusivity,alpha);
            test.verifyEqual(result.Details.x,baseline.Details.x);
            L=full(result.Details.SpatialMatrix);base=full(baseline.Details.SpatialMatrix);
            test.verifyEqual(L,alpha*base,'RelTol',5e-14,'AbsTol',4e-13);
            x=result.Details.x;T=result.Details.finalTime;u0=sin(pi*x);
            continuous=exp(-pi^2*alpha*T)*sin(pi*x);
            test.verifyEqual(result.Details.continuousExact,continuous,'AbsTol',2e-14);
            % Independent spectral evolution, rather than reusing the
            % producer's expm call, checks the retained semidiscrete reference.
            [vectors,diagonal]=eig(L);
            exact=vectors*(exp(diag(diagonal)*T).*(vectors\u0));
            test.verifyEqual(result.Details.semiDiscreteExact,exact,'AbsTol',2e-12);
            test.verifyEqual(result.Details.ExplicitSpectralStepBound, ...
                baseline.Details.ExplicitSpectralStepBound/alpha,'RelTol',5e-13);
            % Classical RK4 on a linear system is the polynomial R(hL).
            % This oracle does not call an MdeMat integrator or its stages.
            h=result.Details.ResearchStudy.ExplicitStep;expected=u0;t=0;
            while t<T
                dt=min(h,T-t);Z=dt*L;
                R=eye(size(L))+Z+Z^2/2+Z^3/6+Z^4/24;
                expected=R*expected;t=min(t+dt,T);
            end
            test.verifyEqual(result.Details.solutions(1,:).',expected,'AbsTol',2e-12);
        end
        function vanDerPolInitialStateSeedsTheSameNonlinearProblemForEveryStage(test)
            initial=[1.3,-.4];
            args=namedargs2cell(exampleTestOptions("vanDerPolExample",struct( ...
                'methods',"Exrk4",'initialState',initial)));
            result=vanDerPolExample(args{:});
            test.verifyEqual(result.Details.initialState,initial.');
            test.verifyEqual(result.Details.ResearchStudy.InitialState,initial.');
            times=result.Details.times{1};actual=result.Details.solutions{1};mu=result.Details.mu;
            expected=rk4Trajectory(@(u,~)[u(2);mu*(1-u(1)^2)*u(2)-u(1)],initial.',times);
            test.verifyEqual(actual(:,1),initial.');test.verifyEqual(actual,expected,'AbsTol',3e-13);
            test.verifyEqual(result.Tables.TransientDiagnostics.Position,actual(1,end));
            test.verifyEqual(result.Tables.TransientDiagnostics.Velocity,actual(2,end));
        end
        function newControlsRetainSourceDefaultsAndMathematicalDomains(test)
            examples=["protheroRobinsonExample","protheroRobinsonConvergenceStudy","heatEquationExample","vanDerPolExample"];
            keys=["lambda","lambda","diffusivity","initialState"];defaults={-100,-50,1,[2,0]};
            for index=1:numel(examples)
                definition=mdemat.application.experiment.exampleDefinition(examples(index));
                test.verifyTrue(definition.Runnable,examples(index));
                test.verifyEqual(definition.SourceDefaults.(keys(index)),defaults{index});
                parameter=definition.Parameters(string({definition.Parameters.Name})==keys(index));
                test.verifyNotEqual(parameter.Label,parameter.Name);
            end
            test.verifyError(@()mdemat.application.experiment.validateRequest("heatEquationExample", ...
                struct('diffusivity',0)),'mdemat:experiment:InvalidParameter');
            test.verifyError(@()mdemat.application.experiment.validateRequest("vanDerPolExample", ...
                struct('initialState',[1,2,3])),'mdemat:experiment:InvalidParameter');
            test.verifyError(@()mdemat.application.experiment.validateRequest("protheroRobinsonExample", ...
                struct('lambda',Inf)),'mdemat:experiment:InvalidParameter');
            signed=mdemat.application.experiment.validateRequest("protheroRobinsonExample",struct('lambda',2));
            test.verifyEqual(signed.Parameters.lambda,2);
        end
    end
end

function values=rk4Trajectory(rhs,initial,times)
values=zeros(numel(initial),numel(times));values(:,1)=initial;
for index=2:numel(times)
    t=times(index-1);h=times(index)-t;u=values(:,index-1);
    k1=rhs(u,t);k2=rhs(u+h*k1/2,t+h/2);
    k3=rhs(u+h*k2/2,t+h/2);k4=rhs(u+h*k3,t+h);
    values(:,index)=u+h*(k1+2*k2+2*k3+k4)/6;
end
end
