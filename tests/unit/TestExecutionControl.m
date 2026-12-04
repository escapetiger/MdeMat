classdef TestExecutionControl < matlab.unittest.TestCase
    methods (TestClassSetup)
        function legacyFixture(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','unit','fixtures','runtime')));
        end
    end
    methods (Test)
        function physicalRecoveryNotifiesWithoutInventingAnotherAcceptedStep(test)
            raw=0;sampled=0;seen=[];control=mdemat.common.execution.RunControl(@observe);
            event=struct('Kind','accepted','Index',1,'Time',.25);
            control.boundary(event,2);
            control.replaceSnapshot(struct('U',7,'Time',.25),event);
            test.verifyEqual(raw,1);test.verifyEqual(sampled,1);
            test.verifyEqual(control.AcceptedSteps,1);test.verifyEqual(control.Time,.25);
            test.verifyEqual(control.Boundary,event);test.verifyEqual(control.Snapshot.Event,event);
            test.verifyEqual(control.CurrentBoundary,event);test.verifyEqual(seen.U,7);
            test.verifyTrue(control.Snapshot.Physical);
            function observe(notice)
                if strcmp(notice.Kind,'accepted'),raw=raw+1;
                elseif strcmp(notice.Kind,'sampled')
                    sampled=sampled+1;seen=control.Snapshot.Value;
                    test.verifyEqual(notice.AcceptedKind,'accepted');test.verifyTrue(notice.Physical);
                end
            end
        end
        function physicalObservationFailureRetainsTheCommittedPhysicalTuple(test)
            control=mdemat.common.execution.RunControl(@observe);
            event=struct('Kind','accepted','Index',1,'Time',.25);
            control.boundary(event,2);value=struct('U',7,'Time',.25);
            control.replaceSnapshot(value,event);
            test.verifyEqual(control.AcceptedSteps,1);test.verifyEqual(control.Snapshot.Value,value);
            test.verifyTrue(control.Snapshot.Physical);report=control.finish('COMPLETED',struct());
            test.verifyNotEmpty(report.ObservationErrors);
            function observe(notice)
                if strcmp(notice.Kind,'sampled'),error('mdemat:test:PhysicalObserver','Observation failed.');end
            end
        end
        function destructiveMutableFailureInvalidatesOnlyItsBorrowedAcceptedValue(test)
            control=mdemat.common.execution.RunControl();scope=mdemat.common.execution.controlScope(control);
            initial=mdemat.custom.execution.State();initial.Dofs=struct('X',0);
            process=struct('Advance',@damageOnSecondStep,'Mutable',true);
            [final,report]=mdemat.common.execution.evolve([],initial,[0,1],process, ...
                stepSize=.1,onFailure="return");
            test.verifyEqual(initial.Dofs.X,99);test.verifyEmpty(final);test.verifyFalse(report.StateAvailable);
            test.verifyEqual(control.AcceptedSteps,1);test.verifyEqual(control.Time,.1,AbsTol=eps);
            test.verifyFalse(control.Snapshot.Available);test.verifyEmpty(control.Snapshot.Value);
            test.verifyEqual(control.Snapshot.Report.Error.Identifier,'mdemat:test:MutableFailure');
            observation=control.finish('FAILED',struct());
            test.verifyFalse(observation.StateAvailable);test.verifyNotEmpty(observation.StateUnavailableReason);
            clear scope
        end
        function failureInTheNextPreparedProcessKeepsThePreviousCompletedCase(test)
            control=mdemat.common.execution.RunControl();scope=mdemat.common.execution.controlScope(control);
            study=mdemat.common.execution.Study({0,10},@solve);
            test.verifyError(@()study.run(),'mdemat:test:MutableFailure');
            test.verifyEqual(control.CompletedCases,1);test.verifyEqual(control.Time,1);
            test.verifyTrue(control.Snapshot.Available);test.verifyEqual(control.Snapshot.Value,1);
            test.verifyEqual(control.Boundary.Kind,'case');test.verifyEqual(control.Boundary.Index,1);
            test.verifyEqual(control.CurrentBoundary.Kind,'prepared');
            test.verifyEqual(control.Snapshot.Report.Status,'COMPLETED');
            test.verifyFalse(control.ProcessReports{end}.StateAvailable);
            clear scope
            function [value,report]=solve(item,~)
                if item==0
                    process=struct('Advance',@add);
                    [value,report]=mdemat.common.execution.evolve([],0,[0,1],process,stepSize=1);
                else
                    state=mdemat.custom.execution.State();state.Dofs=struct('X',item);
                    process=struct('Advance',@damageImmediately,'Mutable',true);
                    [value,report]=mdemat.common.execution.evolve([],state,[0,1],process,stepSize=1);
                end
            end
            function [value,work,info]=add(~,value,ends,work)
                value=value+diff(ends);info=struct('Accepted',true);
            end
        end
        function independentPhysicalValuesSurviveADamagedBorrowedWorkspace(test)
            control=mdemat.common.execution.RunControl();scope=mdemat.common.execution.controlScope(control);
            initial=mdemat.custom.execution.State();initial.Dofs=struct('X',0);
            process=struct('Advance',@damageOnSecondStep,'Mutable',true);
            [~,report]=mdemat.common.execution.evolve([],initial,[0,1],process, ...
                stepSize=.1,onFailure="return",observer=@physical);
            test.verifyFalse(report.StateAvailable);test.verifyEqual(initial.Dofs.X,99);
            test.verifyTrue(control.Snapshot.Available);test.verifyTrue(control.Snapshot.Physical);
            test.verifyEqual(control.Snapshot.Value.U,1);test.verifyEqual(control.Snapshot.Value.Time,.1,AbsTol=eps);
            clear scope
            function physical(event,~)
                if strcmp(event.Kind,'accepted')
                    control.replaceSnapshot(struct('U',initial.Dofs.X,'Time',event.Time),event);
                end
            end
        end
        function readingExistingMemoryObservationsDoesNotSampleAgain(test)
            control=mdemat.common.execution.RunControl();first=control.memoryObservation();
            for index=1:100,value=control.memoryObservation();end
            test.verifyEqual(value,first);
            test.verifyEqual(value.SampleCount,1);test.verifyFalse(value.PeakMeasured);
        end
        function aNewPreparedCaseCannotReplaceThePreviousAcceptedResult(test)
            control=mdemat.common.execution.RunControl(@stopInSecondPreparation);
            scope=mdemat.common.execution.controlScope(control);
            study=mdemat.common.execution.Study({0,10},@solve);
            test.verifyError(@()study.run(),'mdemat:execution:Stopped');
            test.verifyEqual(control.CompletedCases,1);test.verifyEqual(control.AcceptedSteps,1);
            test.verifyEqual(control.Snapshot.Value,1);test.verifyEqual(control.Time,1);
            test.verifyEqual(control.Boundary.Kind,'case');test.verifyEqual(control.Boundary.Index,1);
            test.verifyEqual(control.CurrentBoundary.Kind,'prepared');
            test.verifyEqual(control.CurrentBoundary.Time,0);
            report=control.finish('PARTIAL',struct());
            test.verifyEqual(report.Time,1);test.verifyEqual(report.Boundary.Index,1);
            clear scope
            function [value,report]=solve(initial,~)
                process=struct('Advance',@advance);
                [value,report]=mdemat.common.execution.evolve([],initial,[0,1],process,stepSize=1);
            end
            function [value,work,info]=advance(~,value,ends,work)
                value=value+diff(ends);info=struct('Accepted',true);
            end
        end
        function legacySchemeStopsBeforeCompletionAndFreezesItsAcceptedClock(test)
            scheme=TestExecutionProcessFinalizeProbe();
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2), ...
                mdemat.common.fem.orthotopeExpansion(1,1));
            state=mdemat.custom.execution.SpatialState(space);
            control=mdemat.common.execution.RunControl(@stopAtFirstStep);
            scope=mdemat.common.execution.controlScope(control);
            test.verifyError(@()scheme.run(state),'mdemat:execution:Stopped');
            accepted=control.Snapshot.Value;
            test.verifyEqual(scheme.CompletionCount,0);
            test.verifyEqual(scheme.LastRunReport.Status,'PARTIAL');
            test.verifyEqual(accepted.Dofs,state.Dofs);test.verifyEqual(accepted.AcceptedTime,.1,AbsTol=eps);
            scheme.TDisc.reset();
            test.verifyEqual(accepted.AcceptedTime,.1,'The retained state must not follow a later reset.',AbsTol=eps);
            clear scope
        end
        function acceptedStepsStopOnlyAfterCommitAndResourceRelease(test)
            control=mdemat.common.execution.RunControl(@stopAtSecondStep);
            scope=mdemat.common.execution.controlScope(control);
            released=0;advanced=0;
            process=struct('Advance',@advance,'Release',@release);
            test.verifyError(@()mdemat.common.execution.evolve([],0,[0,1],process,stepSize=.1), ...
                'mdemat:execution:Stopped');
            test.verifyEqual(advanced,2);test.verifyEqual(released,1);
            test.verifyEqual(control.AcceptedSteps,2);test.verifyEqual(control.Time,.2,AbsTol=eps);
            test.verifyEqual(control.Snapshot.Value,2);test.verifyTrue(control.HasAcceptedResult);
            test.verifyEqual(control.ProcessReports{end}.Status,'PARTIAL');
            report=control.finish('PARTIAL',struct('Id','test'));
            test.verifyGreaterThanOrEqual(report.Memory.SampleCount,2);test.verifyFalse(report.Memory.PeakMeasured);
            test.verifyTrue(mdemat.utils.base.isPlainValue(report));
            clear scope
            test.verifyEmpty(mdemat.common.execution.currentControl());
            function [value,work,info]=advance(~,value,~,work)
                advanced=advanced+1;value=value+1;info=struct('Accepted',true);
            end
            function release(~),released=released+1;end
        end
        function steadyProcessFinishesItsAtomicSolveBeforeStopping(test)
            control=mdemat.common.execution.RunControl(@stopAfterSolve);
            scope=mdemat.common.execution.controlScope(control);
            finished=0;released=0;
            algorithm=struct('Solve',@solve,'Finish',@finish,'Release',@release);
            test.verifyError(@()mdemat.common.execution.solve(3,algorithm),'mdemat:execution:Stopped');
            test.verifyEqual(finished,1);test.verifyEqual(released,1);
            test.verifyEqual(control.Snapshot.Value,7);test.verifyTrue(control.HasAcceptedResult);
            test.verifyEqual(control.AcceptedSteps,0);test.verifyEmpty(control.Time);
            clear scope
            function [value,report]=solve(problem,~),value=2*problem;report=struct('Residual',0);end
            function [value,report]=finish(~,value,~,report),value=value+1;finished=finished+1;end
            function release(~),released=released+1;end
        end
        function studyRetainsOnlyCompletedCaseAssessments(test)
            control=mdemat.common.execution.RunControl(@stopAtSecondCase);
            scope=mdemat.common.execution.controlScope(control);
            study=mdemat.common.execution.Study(num2cell(1:5),@solve, ...
                assess=@(~,value,~,~)value,summary=@summarize);
            test.verifyError(@()study.run(),'mdemat:execution:Stopped');
            test.verifyEqual(study.Status,"PARTIAL");test.verifyEqual(study.Report.CompletedCases,2);
            test.verifyEqual(study.Results(1:2),{1;4});test.verifyEmpty(study.Results{3});
            test.verifyEqual(study.Tables.Accuracy.Value,[1;4]);
            test.verifyEqual(control.CompletedCases,2);test.verifyEqual(control.RequestedCases,5);
            clear scope
            function [value,report]=solve(item,~),value=item^2;report=struct('Status','COMPLETED');end
            function tables=summarize(values)
                tables=struct('Accuracy',table(cell2mat(values),'VariableNames',{'Value'}));
            end
        end
        function accuracyTableKeepsCompletedLevelsWithoutInventingRemainingRows(test)
            control=mdemat.common.execution.RunControl(@stopAtSecondCase);
            scope=mdemat.common.execution.controlScope(control);
            cases=struct('H',{.5,.25,.125},'Dt',{0,0,0});
            test.verifyError(@()mdemat.common.execution.accuracyStudy(cases,@solve,stationary=true), ...
                'mdemat:execution:Stopped');
            accuracy=control.Tables.Accuracy;
            test.verifyEqual(height(accuracy),2);test.verifyEqual(accuracy.H,[.5;.25]);
            test.verifyTrue(isnan(accuracy.L2Order(1)));test.verifyEqual(accuracy.L2Order(2),2,AbsTol=eps);
            test.verifyEqual(control.CompletedCases,2);test.verifyEqual(control.RequestedCases,3);
            clear scope
            function [value,report]=solve(item,~)
                value=struct('H',item.H,'Dt',0,'Dofs',10,'Time',0, ...
                    'L1',item.H^2,'L2',item.H^2,'LInf',item.H^2);
                report=struct('Status','COMPLETED');
            end
        end
        function heatStopRetainsFullPhysicalCoefficientsRatherThanReducedCoordinates(test)
            mesh=mdemat.common.geometry.boxMesh([0,1],4);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1));
            initial=mdemat.common.fem.interpolateField(space,@(X)1+sin(pi*X(1,:,:)));
            solver=mdemat.application.parabolic.HeatSolver(space);
            control=mdemat.common.execution.RunControl(@stopAtFirstStep);
            scope=mdemat.common.execution.controlScope(control);
            test.verifyError(@()solver.solve(initial,.1,dt=.01,dirichlet=1), ...
                'mdemat:execution:Stopped');
            value=control.Snapshot.Value;
            test.verifyEqual(solver.Status,"PARTIAL");test.verifyEqual(value.Time,.01,AbsTol=eps);
            test.verifyEqual(size(value.U,1),space.NGlobalDofs);
            test.verifyLessThan(size(solver.ReducedState,1),size(value.U,1));
            test.verifyEqual(value.Constraints.Matrix*value.U,value.Constraints.Values,AbsTol=3e-14);
            test.verifyEqual(solver.Solution.U,value.U);
            clear scope
        end
    end
end

function stopAtFirstStep(event)
if strcmp(event.Kind,'accepted')&&event.Index==1
    control=mdemat.common.execution.currentControl();control.requestStop();
end
end
function stopInSecondPreparation(event)
control=mdemat.common.execution.currentControl();
if strcmp(event.Kind,'prepared')&&control.CompletedCases==1,control.requestStop();end
end
function stopAtSecondStep(event)
if strcmp(event.Kind,'accepted')&&event.Index==2
    control=mdemat.common.execution.currentControl();control.requestStop();
end
end
function stopAfterSolve(event)
if strcmp(event.Kind,'solved')
    control=mdemat.common.execution.currentControl();control.requestStop();
end
end
function stopAtSecondCase(event)
if strcmp(event.Kind,'case')&&event.Index==2
    control=mdemat.common.execution.currentControl();control.requestStop();
end
end
function [value,work,info]=damageOnSecondStep(~,value,ends,work)
if ends(2)>.1
    value.Dofs.X=99;error('mdemat:test:MutableFailure','The current mutable candidate was damaged.');
end
value.Dofs.X=value.Dofs.X+1;info=struct('Accepted',true);
end
function [value,work,info]=damageImmediately(~,value,~,work) %#ok<STOUT>
value.Dofs.X=99;error('mdemat:test:MutableFailure','Preparation completed but no new step was accepted.');
end
