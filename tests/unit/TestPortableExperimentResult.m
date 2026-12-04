classdef TestPortableExperimentResult < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    methods (Test)
        function nativeValuesSparseComplexArraysAndKnownMeshRoundTripExactly(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],4);
            values=sparse([1,3],[2,1],[2+3i,-4i],3,2);
            solution=struct('U',values,'Time',.125,'Trajectory',single([1,2;3,4]), ...
                'Flags',logical([1,0]),'Code',uint8([0,128,255]),'Grid',mesh,'Callback',@neverInvoke);
            accuracy=table([1;2],[.25;.0625],'VariableNames',{'Level','L2'});
            accuracy.Properties.UserData=struct('Exact',true,'Reference',"manufactured");
            source=mdemat.common.execution.exampleResult("ode","export-test","structured", ...
                solution=solution,tables=struct('Accuracy',accuracy));
            record=mdemat.application.experiment.portableResult(source);
            test.verifyTrue(mdemat.utils.base.isPlainValue(record));
            file=string(tempname)+".json";test.addTeardown(@()removeFile(file));
            mdemat.utils.io.writeRecord(file,record);saved=mdemat.utils.io.readRecord(file);
            test.verifyEqual(saved.Schema,'MdeMat.portableExampleResult');test.verifyFalse(saved.ResumeSupported);
            test.verifyEqual(saved.Result.Solution.U,values);test.verifyTrue(issparse(saved.Result.Solution.U));
            test.verifyEqual(saved.Result.Solution.Trajectory,solution.Trajectory);
            test.verifyEqual(saved.Result.Solution.Code,solution.Code);test.verifyEqual(saved.Result.Solution.Flags,solution.Flags);
            test.verifyEqual(saved.Result.Solution.Grid.Record,mdemat.data.mesh.describeRepresentation(mesh));
            test.verifyEqual(saved.Result.Tables.Accuracy.Schema,'MdeMat.tableValues');
            test.verifyEqual(saved.Result.Tables.Accuracy.Columns{2}.Data,accuracy.L2);
            test.verifyEqual(saved.Result.Tables.Accuracy.Properties.UserData,accuracy.Properties.UserData);
            test.verifyEqual({saved.Omissions.Type},{'function_handle'});
            test.verifyEqual(saved.Omissions.Path,'$.Result.Solution.Callback');
        end
        function aStoppedHeatRunExportsItsActualAcceptedValuesAndTime(test)
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct())));
            test.addTeardown(@()delete(owner));
            listener=addlistener(owner,'Changed',@stopAccepted);test.addTeardown(@()delete(listener));
            owner.run();test.assertEqual(owner.State,"PARTIAL");
            current=owner.PartialResult;record=mdemat.application.experiment.portableResult(current);
            file=string(tempname)+".mat";test.addTeardown(@()removeFile(file));
            mdemat.utils.io.writeRecord(file,record);saved=mdemat.utils.io.readRecord(file);
            test.verifyEqual(saved.Result.Solution.Values,current.Solution.Values);
            test.verifyEqual(saved.Result.Solution.Time,current.Solution.Time);
            test.verifyEqual(saved.Result.Solution.Time,owner.ObservationReport.Time);
            test.verifyEqual(saved.Result.Solution.Grid.Record,mdemat.data.mesh.describeRepresentation(current.Solution.Grid));
            test.verifyEqual(saved.Result.Report.ObservationReport.AcceptedSteps,1);
            test.verifyFalse(saved.ResumeSupported);
            function stopAccepted(~,~)
                if owner.State=="RUNNING"&&isfield(owner.Progress,'AcceptedStep')&&owner.Progress.AcceptedStep>0
                    owner.cancel();
                end
            end
        end
    end
end
function neverInvoke()
error('mdemat:test:PortableCallback','An export must never execute a callback.');
end
function removeFile(file)
if isfile(file),delete(file);end
end
