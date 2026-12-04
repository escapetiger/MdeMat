classdef TestAccuracyStudy < matlab.unittest.TestCase
    methods (Test)
        function unequalRefinementRatiosUseTheDeclaredAxis(test)
            cases=struct('H',{.5,.2,.05},'Dt',{0,0,0});
            r=mdemat.common.execution.accuracyStudy(cases,@spatial,stationary=true);
            test.verifyEqual(r.Tables.Accuracy.L2Order(2:end),[2;2],AbsTol=3e-14);
            test.verifyEqual(r.Report.ScientificStatus,"CONTROLLED");
            test.verifyEqual(r.Tables.Accuracy.Dt,zeros(3,1));
        end
        function temporalAndJointExperimentsKeepDifferentInterpretations(test)
            cases=struct('H',{.1,.1,.1},'Dt',{.1,.04,.01});
            r=mdemat.common.execution.accuracyStudy(cases,@temporal,mode="time");
            test.verifyEqual(r.Tables.Accuracy.L2Order(2:end),[1;1],AbsTol=3e-14);
            test.verifyEqual(r.Tables.Accuracy.Properties.UserData.RateAxis,"dt");
            cases=struct('H',{.5,.25,.125},'Dt',{.1,.05,.025});
            r=mdemat.common.execution.accuracyStudy(cases,@temporal,mode="joint");
            test.verifyEqual(r.Tables.Accuracy.L2Order(2:end),[1;1],AbsTol=3e-14);
            test.verifyEqual(r.Tables.Accuracy.Properties.UserData.RateAxis,"h");
        end
        function completionDoesNotCertifyContaminatedErrors(test)
            cases=struct('H',{.5,.25},'Dt',{.1,.1});
            r=mdemat.common.execution.accuracyStudy(cases,@polluted);
            test.verifyEqual(r.Report.Status,'COMPLETED');
            test.verifyEqual(r.Report.ScientificStatus,"UNRESOLVED_CONTAMINATION");
            test.verifyFalse(any(r.Tables.Accuracy.IsolationPassed));
            test.verifyEqual(r.Tables.Accuracy.L2Order(2),2,AbsTol=3e-14);
        end
        function inconsistentRefinementOrAssessmentIsRejected(test)
            cases=struct('H',{.5,.25},'Dt',{.1,.05});
            test.verifyError(@()mdemat.common.execution.accuracyStudy(cases,@spatial), ...
                'mdemat:study:Refinement');
            cases(2).Dt=.1;
            test.verifyError(@()mdemat.common.execution.accuracyStudy(cases,@mismatch), ...
                'mdemat:study:ScaleMismatch');
        end
        function failedNumericsCannotBeCertifiedByAnErrorTable(test)
            cases=struct('H',{.5,.25},'Dt',{0,0});
            r=mdemat.common.execution.accuracyStudy(cases,@failed,stationary=true);
            test.verifyEqual(r.Report.Status,'FAILED');
            test.verifyEqual(r.Report.ScientificStatus,"NUMERICAL_FAILURE");
        end
    end
end
function [r,info]=spatial(item,~)
r=record(item,item.H^2);info=struct('Status','COMPLETED');
end
function [r,info]=temporal(item,~)
r=record(item,item.Dt);r.ControlL1=item.Dt^3;r.ControlL2=item.Dt^3;r.ControlLInf=item.Dt^3;
info=struct('Status','COMPLETED');
end
function [r,info]=polluted(item,index)
[r,info]=spatial(item,index);r.ControlL1=1;r.ControlL2=1;r.ControlLInf=1;
end
function [r,info]=mismatch(item,index)
[r,info]=spatial(item,index);r.H=2*item.H;
end
function [r,info]=failed(item,index)
[r,info]=spatial(item,index);info.Status='FAILED';
end
function r=record(item,e)
r=struct('H',item.H,'Dt',item.Dt,'Dofs',8,'Time',1,'L1',e,'L2',e,'LInf',e);
end
