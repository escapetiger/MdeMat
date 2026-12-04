classdef TestAcceptedSnapshotSupplier < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % Accepted history is borrowed on demand, never retained across steps.
    methods (Test)
        function anUnobservedBoundaryDoesNotEvaluateOrRetainTheSupplier(test)
            control=mdemat.common.execution.RunControl();calls=0;released=false;
            supplier=ownedSupplier(@()release(),@()sample());
            control.boundary(event(.25),3,struct(),supplier);
            test.verifyEqual(calls,0);test.verifyEqual(control.sampleSnapshotValue(),3);
            clear supplier
            test.verifyTrue(released,'A notified boundary must not pin captured history or resources.');
            test.verifyEqual(control.AcceptedSteps,1);test.verifyEqual(control.Time,.25);
            function value=sample(),calls=calls+1;value=7;end
            function release(),released=true;end
        end
        function onlyTheSynchronousObserverBorrowsTheActualExtendedValue(test)
            control=[];sampled=[];calls=0;
            control=mdemat.common.execution.RunControl(@observe);
            control.boundary(event(.5),3,struct(),@capture);
            test.verifyEqual(calls,1);test.verifyEqual(sampled,struct('Times',[0,.25,.5],'Trajectory',[1,2,3]));
            test.verifyEqual(control.sampleSnapshotValue(),3);
            test.verifyEqual(control.Snapshot.Value,3);test.verifyEqual(control.AcceptedSteps,1);
            test.verifyEmpty(control.ObservationErrors);
            control.finish('COMPLETED',struct());
            function value=capture()
                calls=calls+1;value=struct('Times',[0,.25,.5],'Trajectory',[1,2,3]);
            end
            function observe(~),sampled=control.sampleSnapshotValue();end
        end
        function supplierFailureDoesNotInvalidateOrRecountTheAcceptedState(test)
            control=[];control=mdemat.common.execution.RunControl(@observe);
            control.boundary(event(.75),4,struct(),@fail);
            test.verifyEqual(control.Snapshot.Value,4);test.verifyEqual(control.sampleSnapshotValue(),4);
            test.verifyEqual(control.AcceptedSteps,1);test.verifyEqual(control.Time,.75);
            test.verifyTrue(control.HasAcceptedResult);test.verifyNumElements(control.ObservationErrors,1);
            test.verifyEqual(control.ObservationErrors.Identifier,'mdemat:test:SnapshotSupply');
            control.finish('COMPLETED',struct());
            function value=fail() %#ok<STOUT>
                error('mdemat:test:SnapshotSupply','An observer-only history sample failed.');
            end
            function observe(~),control.sampleSnapshotValue();end
        end
        function theOdeBoundaryExposesItsExistingAcceptedTrajectory(test)
            previous=path;test.addTeardown(@()path(previous));
            addpath(fullfile(mdemat.utils.environment.toolboxRoot(),'examples'));
            request=mdemat.application.experiment.validateRequest("vanDerPolExample",exampleTestOptions("vanDerPolExample",struct('methods',"Exrk4")));
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()delete(owner));
            control=[];received=[];control=mdemat.common.execution.RunControl(@observe);
            scope=mdemat.common.execution.controlScope(control);
            try
                times=[0,.1,.2];trajectory=[2,1.9,1.8;0,-.1,-.2];
                value=struct('U',trajectory(:,end),'Time',times(end),'Method',"Exrk4");
                mdematstudy.odeBoundary("Exrk4",.2,2,value,struct('Dt',.1),@capture);
                test.verifyEqual(received.Solution.Times,times);
                test.verifyEqual(received.Solution.Trajectory,trajectory);
                test.verifyEqual(control.Snapshot.Value,value);
                test.verifyEqual(control.AcceptedSteps,1);test.verifyEmpty(control.ObservationErrors);
            catch failure
                control.finish('FAILED',struct());clear scope
                rethrow(failure);
            end
            % The nested observer shares this test workspace. Explicitly
            % finish it before releasing its control-scope cleanup value so
            % the fixture cannot pin the process-wide registry through a
            % Callback -> workspace -> scope -> control reference cycle.
            control.finish('COMPLETED',struct());clear scope
            test.verifyEmpty(mdemat.common.execution.currentControl());
            function result=capture()
                result=value;result.Times=times;result.Trajectory=trajectory;
            end
            function observe(~)
                received=mdemat.application.experiment.acceptedResult(owner);
            end
        end
    end
end

function value=event(time)
value=struct('Kind','accepted','Time',time,'Index',1);
end
function supplier=ownedSupplier(release,sample)
lease=onCleanup(release);
supplier=@()sampleOwned(lease,sample);
end
function value=sampleOwned(~,sample)
value=sample();
end
