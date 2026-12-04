classdef TestNonuniformTransportExamples < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % The public experiment owns a mathematical problem, not a mesh/solver ID.
    properties (TestParameter)
        Entry={"periodicTransportStudy","inflowTransportStudy","discontinuousTransportStudy"}
        Dimension={1,2,3}
    end
    methods (TestClassSetup)
        function enableExamples(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.toolboxRoot(),'examples','hyperbolic')));
        end
    end
    methods (Test)
        function gradedGridReachesTheActualAcceptedState(test,Entry,Dimension)
            grading=ones(1,Dimension);grading(1)=2;
            factory=exampleTestFactory(Entry);
            args=namedargs2cell(exampleTestOptions(Entry,struct( ...
                'method',"sldg",'integrator',"be",'meshType',"structured",'meshGrading',grading, ...
                'dimension',Dimension,'resolution',2,'degree',1)));
            result=factory(args{:});
            mesh=result.State.XDisc.Mesh;
            test.verifyClass(mesh,'mdemat.data.mesh.Grid');
            test.verifyFalse(mesh.IsUniform);
            test.verifyEqual(result.Details.MeshSelection.Grading,grading);
            test.verifyEqual(result.State.AcceptedTime,.002,AbsTol=eps);
            test.verifyTrue(all(isfinite(result.State.Dofs.U),'all'));
            % A quadratic power map places the middle node at one quarter
            % of the physical extent, independent of domain translation.
            axis=mesh.Vertices{1};width=axis(end)-axis(1);
            test.verifyTrue(any(abs(axis-(axis(1)+width/4))<=16*eps(max(1,width))));
            test.verifyGreaterThan(max(diff(axis))/min(diff(axis)),2.9);
            test.verifyEqual(result.Details.Solver.Method,"sldg");
        end

        function fullGradedStudyExportsEveryAssessedLevelAndItsIdentity(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            result=transportStudy(method="sldg",integrator="be", ...
                meshType="structured",meshGrading=1.5,dimension=1, ...
                resolution=4,degree=2,levels=3,finalTime=.002,dt=.001,cfl=[],verbose=0,ckptTimeStamps=[], ...
                outputDirectory=folder.Folder);
            test.verifyEqual(result.Report.Status,'COMPLETED');
            test.verifyEqual(result.Report.RequestedLevels,3);
            test.verifyEqual(result.Report.ActualSolves,3);
            keys=fieldnames(result.Tables);test.assertNumElements(keys,1);
            accuracy=result.Tables.(keys{1});
            test.verifyEqual(accuracy.Properties.UserData.Identity.Field,'U');
            test.verifyEqual(height(accuracy),3);
            test.verifyTrue(all(isfinite(accuracy.L2_Error)));
            test.verifyGreaterThan(min(accuracy.L2_Error),0);
            test.verifyLessThan(max(diff(accuracy.L2_Error)),0);
            test.verifyEqual(accuracy.Properties.UserData.MeshSelection.Grading,1.5);
            test.verifyEqual(result.Details.MeshSelection.Grading,1.5);
            mesh=result.State.XDisc.Mesh;
            test.verifyFalse(mesh.IsUniform);
            test.verifyGreaterThan(max(mesh.Spacings{1})/min(mesh.Spacings{1}),1.5);
            test.verifyEqual(result.State.AcceptedTime,.002,AbsTol=eps);
            test.verifyTrue(isfile(result.Manifest.ManifestFile));
            [restored,manifest]=mdemat.utils.io.readTables(result.Manifest.ManifestFile);
            test.verifyEqual(restored,result.Tables);
            test.verifyEqual(manifest.Status,'COMPLETE');
            test.verifyEqual(numel(manifest.Tables),1);
            directory=fileparts(result.Manifest.ManifestFile);
            test.verifyTrue(isfile(fullfile(directory,manifest.RecordFile)));
            csvFile=fullfile(directory,manifest.Tables(1).CsvFile);
            test.verifyTrue(isfile(csvFile));
            readable=readtable(csvFile,'VariableNamingRule','preserve');
            test.verifyEqual(height(readable),3);
        end

        function workbenchExposesGradingAsAnOrdinarySourceParameter(test,Entry)
            [id,~]=mdemat.application.experiment.migrateSavedExample(Entry,struct());
            item=mdemat.application.experiment.exampleDefinition(id);
            test.verifyTrue(item.Runnable,join(item.SchemaDiagnostics,newline));
            parameter=item.Parameters(string({item.Parameters.Name})=="meshGrading");
            test.verifyNumElements(parameter,1);
            test.verifyEqual(item.SourceDefaults.meshGrading,1);
            test.verifyEqual(item.SampleParameters.meshGrading,1.5);
            request=mdemat.application.experiment.validateRequest(id, ...
                struct('meshGrading',[1.5,1],'dimension',2,'method',"sldg"));
            test.verifyEqual(request.Parameters.meshGrading,[1.5,1]);
            test.verifyError(@()mdemat.application.experiment.validateRequest(id, ...
                struct('meshGrading',0)),'mdemat:experiment:InvalidParameter');
        end
    end
end
