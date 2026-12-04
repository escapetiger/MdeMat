classdef TestFramePacing < matlab.unittest.TestCase
    methods (Test)
        function coldSetupDoesNotFreezeSubsequentFrames(test)
            cold=mdemat.utils.visual.framePacing(20,.1,.25);
            test.verifyEqual(cold.ColdSeconds,20);
            test.verifyEqual(cold.WarmSamples,0);
            test.verifyEqual(cold.QuietSeconds,.1);
            warm=mdemat.utils.visual.framePacing(.01,.1,.25,cold);
            test.verifyEqual(warm.SmoothedSeconds,.01);
            test.verifyEqual(warm.QuietSeconds,.09,'AbsTol',eps);
            test.verifyEqual(warm.Updates,2);
        end
        function warmCostsAndUserBudgetDetermineTheRealDelay(test)
            state=mdemat.utils.visual.framePacing(5,.1,.25);
            state=mdemat.utils.visual.framePacing(.2,.1,.25,state);
            test.verifyEqual(state.QuietSeconds,.6,'AbsTol',eps);
            state=mdemat.utils.visual.framePacing(.04,.1,.25,state);
            test.verifyEqual(state.SmoothedSeconds,.16,'AbsTol',eps);
            test.verifyEqual(state.QuietSeconds,.48,'AbsTol',eps);
            test.verifyEqual(state.ColdSeconds,5);
            test.verifyEqual(state.WarmSamples,2);
        end
        function fullBudgetOnlyCapsTheRequestedFrameRate(test)
            state=mdemat.utils.visual.framePacing(4,.1,1);
            state=mdemat.utils.visual.framePacing(.03,.1,1,state);
            test.verifyEqual(state.QuietSeconds,.07,'AbsTol',eps);
            state=mdemat.utils.visual.framePacing(.2,.1,1,state);
            test.verifyEqual(state.QuietSeconds,0);
            test.verifyEqual(state.TargetFraction,1);
        end
    end
end
