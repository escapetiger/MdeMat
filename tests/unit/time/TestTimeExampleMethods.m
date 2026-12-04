classdef TestTimeExampleMethods < matlab.unittest.TestCase
    methods (TestClassSetup)
        function exampleMethods(test)
            root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','doc')));
        end
    end
    methods (Test)
        function protectedFormulaKeepsTheBackwardEulerResponse(test)
            h=.01;lambda=-10;
            method=methodexamples.LoggedBeIntegrator(.2,"Physics",@(varargin)[]);
            method.setTimeStep(dt=h);method.update(1);before=method.Time;
            value=method.step(L=lambda,S=@(~,t)sin(t));
            test.verifyEqual(value,(1+h*sin(h))/(1-h*lambda),AbsTol=2e-14);
            test.verifyEqual(method.Time,before);test.verifyEqual(method.U0,{1});
        end
        function actualSpecializedFactorsRetainStrangEpochs(test)
            lines=strings(0,1);h=.01;lambda=-10;
            first=methodexamples.LoggedBeIntegrator(.2,"Linear",@logLine);
            second=methodexamples.LoggedBeIntegrator(.2,"Source",@logLine);
            method=mdemat.common.splitting.StrangIntegrator(factors={first,second});
            method.setTimeStep(dt=h);method.update(1);
            value=method.step(L={lambda,[]},S={[],@(~,t)sin(t)});
            a=1/(1-lambda*h/2);
            test.verifyEqual(value,a*(a+h*sin(h)),AbsTol=2e-14);
            test.verifySameHandle(method.Factors{1},first);test.verifySameHandle(method.Factors{2},second);
            test.verifyTrue(any(contains(lines,'Physical interval: [0, 0.005]')));
            test.verifyTrue(any(contains(lines,'Physical interval: [0, 0.01]')));
            test.verifyTrue(any(contains(lines,'Physical interval: [0.005, 0.01]')));
            test.verifyEqual(method.Time.Now,0);test.verifyEqual(first.U0,{1});test.verifyEqual(second.U0,{1});
            function logLine(format,varargin)
                lines(end+1,1)=string(sprintf(format,varargin{:}));
            end
        end
        function independentFormulaCallbacksRemainSupportedWithoutReentry(test)
            method=mdemat.common.dae.structured.BeIntegrator(.2);h=.1;
            method.setTimeStep(dt=h);method.update(1);
            value=method.step(fn=@(owner,~)owner.U0{1}*exp(-owner.StepSize));
            test.verifyEqual(value,exp(-h),AbsTol=eps);
            before=method.captureWorkspace();
            test.verifyError(@()method.step(fn=@(~,~)method.step(L=-1)),'mdemat:ode:RunInProgress');
            test.verifyEqual(method.captureWorkspace(),before);
            test.verifyEqual(method.step(L=-1),1/(1+h),AbsTol=2e-14);
        end
    end
end
