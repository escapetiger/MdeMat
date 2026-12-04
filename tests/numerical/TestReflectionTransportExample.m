classdef TestReflectionTransportExample < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    properties (TestParameter)
        Dimension={1,2,3}
        Method={"sldg","uwdg"}
    end
    methods (TestClassSetup)
        function examplePath(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.toolboxRoot(),'examples','hyperbolic')));
        end
    end
    methods (Test)
        function bothMethodsKeepTheRealReflectedVelocityFields(test,Dimension,Method)
            args=namedargs2cell(exampleTestOptions("reflectionTransportStudy",struct( ...
                'experiment',"benchmark",'method',Method,'dimension',Dimension,'degree',1,'meshGrading',1.5)));
            r=reflectionTransportStudy(args{:});
            nv=2^Dimension;
            test.verifyEqual(r.Version,'1.0.0');test.verifyEqual(r.Report.Status,'COMPLETED');
            test.verifyEqual(r.Solution.Time,.002,AbsTol=eps);
            test.verifySize(r.Solution.U,[r.Solution.Space.NGlobalDofs,nv]);
            test.verifySize(r.Details.Velocities,[Dimension,nv]);
            test.verifyFalse(r.Solution.Space.Mesh.IsUniform);
            test.verifyEqual(height(r.Tables.Accuracy),nv);test.verifyEqual(height(r.Tables.Velocity),nv);
            test.verifyEqual(r.Tables.Velocity.Weight,ones(nv,1)/nv);
            test.verifyTrue(all(isfinite(r.Tables.Accuracy.L2)));
            test.verifyEqual(r.Tables.Diagnostics.MassChange,0,AbsTol=8e-11);
            test.verifyLessThanOrEqual(r.Tables.Diagnostics.FinalL2, ...
                r.Tables.Diagnostics.InitialL2+8e-11);
            test.verifyEmpty(fieldnames(r.Manifest));test.verifyEmpty(r.Visualization);
        end

        function normalSpaceStudyExportsAllLevelsAndVelocityMeaning(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            r=reflectionTransportStudy(experiment="space",method="sldg",resolution=4, ...
                degree=2,levels=3,finalTime=.37,meshGrading=1.4,outputDirectory=folder.Folder);
            test.verifyEqual(r.Report.Status,'COMPLETED');test.verifyEqual(r.Report.ActualSolves,3);
            test.verifyEqual(height(r.Tables.Accuracy),3);test.verifyEqual(height(r.Tables.Diagnostics),3);
            test.verifyEqual(r.Tables.Accuracy.Dt,.37*ones(3,1));
            test.verifyEqual(r.Tables.Accuracy.ControlL2,zeros(3,1));
            test.verifyTrue(all(r.Tables.Accuracy.IsolationPassed));
            test.verifyLessThan(max(diff(r.Tables.Accuracy.L2)),0);
            test.verifyGreaterThan(r.Tables.Accuracy.L2Order(end),2.6);
            test.verifyEqual(r.Tables.Diagnostics.MassChange,zeros(3,1),AbsTol=8e-11);
            test.verifyEqual(r.Solution.Space.Mesh.Vertices{1}(1:4:end),((0:4)/4).^1.4);
            test.verifyTrue(isfile(r.Manifest.ManifestFile));
            restored=mdemat.utils.io.readTables(r.Manifest.ManifestFile);
            test.verifyEqual(restored,r.Tables);
            test.verifyEqual(restored.Velocity.V1,[1;-1]);
            test.verifyNotEmpty(r.Tables.Diagnostics.Properties.UserData.ElapsedSecondsScope);
        end

        function sourceDrivenWorkbenchExposesTheRealVectorControls(test)
            item=mdemat.application.experiment.exampleDefinition("reflectionTransportStudy");
            test.verifyTrue(item.Runnable,join(item.SchemaDiagnostics,newline));
            test.verifyEqual(item.Family,"hyperbolic");
            request=mdemat.application.experiment.validateRequest(item.Id,struct( ...
                'method',"sldg",'dimension',2,'speed',[0,1], ...
                'phase',[.2,.7],'meshGrading',[1.5,1]));
            test.verifyEqual(request.Parameters.speed,[0,1]);
            test.verifyEqual(request.Parameters.meshGrading,[1.5,1]);
            sample=mdemat.application.experiment.validateRequest(item.Id,item.SampleParameters);
            test.verifyFalse(isfield(sample.Parameters,'smoke'));
        end

        function aStoppedExperimentRetainsItsAcceptedVelocityMetadata(test)
            request=mdemat.application.experiment.validateRequest("reflectionTransportStudy",struct( ...
                'experiment',"benchmark",'resolution',3,'degree',1, ...
                'finalTime',.1,'dt',.01,'meshGrading',1.4));
            owner=mdemat.application.experiment.ExperimentRun(request);
            test.addTeardown(@()delete(owner));
            observed=false;listener=addlistener(owner,'Changed',@stopAccepted);
            test.addTeardown(@()delete(listener));result=owner.run();
            test.verifyTrue(observed);test.verifyEqual(owner.State,"PARTIAL");
            test.verifyEmpty(owner.Result);test.verifyNotEmpty(owner.PartialResult);
            test.verifyEqual(result,owner.PartialResult);
            test.verifyGreaterThan(owner.ObservationReport.Time,0);
            test.verifyLessThan(owner.ObservationReport.Time,.1);
            test.verifyEqual(size(result.Solution.U,2),2);
            test.verifyEqual(result.Solution.Velocity,[1,-1]);
            test.verifyEqual(result.Solution.VelocityWeights,[.5;.5]);
            test.verifyEmpty(fieldnames(owner.Error));test.verifyEmpty(owner.ObservationErrors);
            function stopAccepted(~,~)
                if owner.State=="RUNNING"&&isfield(owner.Progress,'Boundary')&& ...
                        strcmp(owner.Progress.Boundary.Kind,'accepted')&&owner.Progress.AcceptedStep>0
                    observed=true;owner.cancel();
                end
            end
        end

        function failedExportReleasesItsOwnFiguresAndPreservesTheCaller(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            caller=figure('Visible','off','Name','Reflection caller');
            test.addTeardown(@()deleteIfFigure(caller));
            reflectionTransportStudy(experiment="benchmark",resolution=2,degree=1, ...
                finalTime=.01,outputDirectory=folder.Folder);
            before=findall(groot,'Type','figure');
            test.verifyError(@()reflectionTransportStudy(experiment="benchmark",resolution=2, ...
                degree=1,finalTime=.01,plot=true,outputDirectory=folder.Folder), ...
                'mdemat:io:FileExists');
            test.verifyTrue(isgraphics(caller));
            after=findall(groot,'Type','figure');
            test.verifyNumElements(after,numel(before));test.verifyEmpty(setdiff(after,before));
        end
    end
end
function deleteIfFigure(value)
if isgraphics(value),delete(value);end
end
