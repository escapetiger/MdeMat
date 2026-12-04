classdef TestStudyObjects < matlab.unittest.TestCase
    methods (Test)
        function repeatedRunIsIndependentAndAssessmentIsExplicit(test)
            study=mdemat.common.execution.Study({2,3},@square, ...
                assess=@(~,v,~,~)v,summary=@(values)sum([values{:}]));
            [values,total,report]=study.run();
            test.verifyEqual(values,{4;9});test.verifyEqual(total,13);
            test.verifyEqual(report.CompletedCases,2);
            test.verifyEqual(study.Report,report);
            study.reset();test.verifyEqual(study.Report.Status,'NOT_STARTED');
            [again,totalAgain]=study.run();
            test.verifyEqual(again,values);test.verifyEqual(totalAgain,total);
        end
        function failuresRemainInspectableAndNextRunStartsFresh(test)
            bad=true;study=mdemat.common.execution.Study({2,3},@solve);
            test.verifyError(@()study.run(),'mdemat:test:StudyFailure');
            test.verifyEqual(study.Results{1},4);test.verifyEmpty(study.Results{2});
            test.verifyEqual(study.Report.Status,'FAILED');
            bad=false;[values,~,report]=study.run();
            test.verifyEqual(values,{4;9});test.verifyEqual(report.Status,'COMPLETED');
            function [value,inner]=solve(x,index)
                if bad&&index==2,error('mdemat:test:StudyFailure','Controlled case failure.');end
                value=x^2;inner=struct();
            end
        end
        function recursiveResetIsRejectedWithoutPoisoningNextRun(test)
            recurse=true;study=mdemat.common.execution.Study({1},@solve);
            test.verifyError(@()study.run(),'mdemat:execution:StudyRunning');
            recurse=false;[values,~,report]=study.run();
            test.verifyEqual(values,{1});test.verifyEqual(report.Status,'COMPLETED');
            function [value,inner]=solve(x,~)
                if recurse,study.reset();end
                value=x;inner=struct();
            end
        end
        function failedLaterCaseRetainsEarlierScientificDiagnostics(test)
            study=mdemat.common.execution.Study({2,3},@solve, ...
                assess=@(~,v,~,~)struct('ExactError',abs(v-4)));
            test.verifyError(@()study.run(),'mdemat:test:StudyLaterFailure');
            test.verifyEqual(study.Report.Cases(1).InnerReport.Iterations,7);
            test.verifyEqual(study.Report.Cases(1).Assessment.ExactError,0);
            test.verifyEqual(study.Report.Cases(1).Status,'COMPLETED');
            test.verifyEqual(study.Report.Cases(2).Status,'FAILED');
            test.verifyEqual(study.Report.CompletedCases,1);
            function [value,inner]=solve(x,index)
                if index==2,error('mdemat:test:StudyLaterFailure','Controlled second case error.');end
                value=x^2;inner=struct('Iterations',7);
            end
        end
    end
end
function [value,inner]=square(x,~)
value=x^2;inner=struct();
end
