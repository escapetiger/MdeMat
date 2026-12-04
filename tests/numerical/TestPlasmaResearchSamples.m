classdef TestPlasmaResearchSamples < matlab.unittest.TestCase
    % Normal samples must bind their declared model controls and execute the
    % actual diagnostics/reference calculation, never a smoke substitution.
    methods (TestClassSetup)
        function enableExamples(test)
            root=mdemat.utils.environment.toolboxRoot();
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples','plasma')));
        end
    end
    methods (Test)
        function scalarSpatialFieldsPreserveIndependentHermiteNorms(test)
            fields=@(X)[1+X(1,:);2-X(1,:);3*X(1,:);X(1,:)-.5];
            shift=[.1;-.2;0;.3];
            for meshType=["structured","unstructured"]
                mesh=mdemat.common.geometry.boxMesh([0,1],3,type=meshType,seed=7);
                space=mdemat.common.fem.Space(mesh, ...
                    mdemat.common.fem.lagrangeElement("interval",1,conformity="L2"));
                coefficients=space.fit(fields);
                changed=space.fit(@(X)fields(X)+shift);
                plan=mdemat.common.fem.samplingPlan(space,2);
                values=mdemat.common.fem.sampleField(space,coefficients,plan,valueLayout="fieldsFirst");
                reference=mdemat.common.fem.sampleField(space,changed,plan,valueLayout="fieldsFirst");
                test.verifySize(values,[4,numel(plan.Weights)]);
                test.verifyNotEqual(size(values,1),size(values,2));
                difference=mdemat.utils.analyze.weightedError(values,reference,plan.Weights);
                tail=mdemat.utils.analyze.weightedError(values,zeros(size(values)),plan.Weights);
                test.verifyEqual(difference.ComponentL2,abs(shift),AbsTol=5e-15);
                test.verifyEqual(tail.ComponentL2,sqrt([7/3;7/3;3;1/12]),AbsTol=5e-15);
            end
        end

        function normalOrderSampleRetainsEveryDiagnosticBranch(test)
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            definition=mdemat.application.experiment.exampleDefinition("plasmaOrderStudy");
            parameters=definition.SampleParameters;
            test.verifyFalse(isfield(parameters,'smoke'));
            test.verifyTrue(all(structfun(@(x)x,parameters.runTests)));
            test.verifyTrue(isfield(parameters,'nxList'));
            for meshType=["structured","unstructured"]
                parameters.meshType=meshType;
                result=runSample(definition.Id,parameters);
                study=parameters;
                test.verifyNumElements(fieldnames(result.Tables),6);
                test.verifyEqual(result.State.History.time(end),parameters.finalTime,AbsTol=2e-15);
                test.verifyTrue(all(isfinite(result.State.Dofs.D),'all'));
                for index=[1,2,3,5]
                    tab=result.Tables.(sprintf('Study%d',index));
                    identity=tab.Properties.UserData;
                    test.verifyEqual(identity.Nx,reshape(study.nxList,1,[]));
                    test.verifyEqual(identity.FinalTime,parameters.finalTime);
                    test.verifyEqual(identity.ModeSplit,study.splitMode);
                    verifyModePartition(test,tab,study.splitMode);
                    test.verifyEqual(tab.nx,reshape(study.nxList(1:end-1),[],1));
                    test.verifyEqual(identity.PlotXAxis,'nx');
                    test.verifyEqual(identity.PlotScale,'loglog');
                    test.verifyTrue(all(ismember({'D_all','Psi','Q'},identity.ErrorColumns)));
                end
                sensitivity=result.Tables.Study4;
                test.verifyEqual(sensitivity.nx,study.dtMeshes(:));
                test.verifyEqual(sensitivity.Properties.UserData.Comparison,'same-space time-step differences');
                test.verifyEqual(sensitivity.Properties.UserData.TimeSteps, ...
                    sensitivity.dt./[1,2,4]);
                tail=result.Tables.Study6;
                test.verifyEqual(tail.k,(0:study.tailModes-1).');
                test.verifyEqual(tail.Properties.UserData.ExcludedHermiteIndices,0);
                test.verifyTrue(all(isnan(tail{1,3:end}),'all'));
                test.verifyTrue(all(isfinite(tail{2:end,3:end}),'all'));
                presentation=mdemat.application.experiment.resultPresentation(result);
                test.verifyNumElements(presentation.Tables,6);
                report=mdemat.application.experiment.scientificReport(result);
                test.verifyTrue(all(isfield(report.Accuracy,{'Study1','Study2','Study3','Study4','Study5'})));
                test.verifyTrue(isfield(report.Diagnostics,'Study6'));
                index=find([presentation.Views.Kind]=="table"&[presentation.Views.Y]=="D_all",1);
                test.assertNotEmpty(index);
                view=presentation.Views(index);samples=mdemat.application.experiment.resultViewData(result,view);
                test.verifyEqual(view.X,"nx");
                test.verifyEqual(samples.X,result.Tables.(view.Path{2}).nx);
                test.verifyEmpty(fieldnames(result.Manifest));
            end
            listing=dir(pwd);test.verifyEmpty(listing(~[listing.isdir]));
        end

        function normalReferenceSampleRetainsFineReferenceAndItsControl(test)
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            definition=mdemat.application.experiment.exampleDefinition("plasmaReferenceStudy");
            parameters=definition.SampleParameters;
            test.verifyFalse(isfield(parameters,'smoke'));
            test.verifyTrue(parameters.referenceCheck);
            test.verifyTrue(isfield(parameters,'studies')&&isfield(parameters.studies,'nx'));
            for meshType=["structured","unstructured"]
                parameters.meshType=meshType;
                result=runSample(definition.Id,parameters);
                study=parameters;tab=result.Tables.Study1;
                identity=tab.Properties.UserData;
                test.verifyNumElements(fieldnames(result.Tables),numel(study.tau0)*numel(study.studies));
                test.verifyEqual(tab.nx,study.studies(1).nx(:));
                test.verifyEqual(tab.nCells,tab.nx/2);
                test.verifyEqual(tab.nModes,study.studies(1).nModes(:));
                test.verifyEqual(identity.ReferenceNx,study.referenceNx);
                test.verifyEqual(identity.ReferenceModes,study.referenceModes);
                test.verifyTrue(identity.ReferenceCheckEnabled);
                test.verifyTrue(isfinite(identity.ReferenceErrorEstimate));
                test.verifyGreaterThanOrEqual(identity.ReferenceErrorEstimate,0);
                test.verifyEqual(tab.NearRefError,tab.D_all<10*identity.ReferenceErrorEstimate);
                test.verifyEqual(identity.ReferenceSource,'computed');
                test.verifyEqual(identity.ReferenceTimeStep,parameters.dt);
                test.verifyEqual(identity.FinalTime,parameters.finalTime);
                verifyModePartition(test,tab,study.splitMode);
                test.verifyEqual(result.State.History.time(end),parameters.finalTime,AbsTol=2e-15);
                test.verifyTrue(all(isfinite(result.State.Dofs.D),'all'));
                test.verifyEmpty(fieldnames(result.Manifest));
            end
            listing=dir(pwd);test.verifyEmpty(listing(~[listing.isdir]));
        end
    end
end

function result=runSample(id,parameters)
request=mdemat.application.experiment.validateRequest(id,parameters);
args=namedargs2cell(request.Parameters);
result=feval(char(id),args{:});
end

function verifyModePartition(test,tab,split)
low=tab.(sprintf('D_k_lt_%d',split));high=tab.(sprintf('D_k_ge_%d',split));
test.verifyTrue(all(isfinite(tab.D_all)&tab.D_all>=0));
% The total norm is the Euclidean norm of orthogonal Hermite-mode spatial
% L2 errors. Check its mathematical split at roundoff, not an empirical rate.
scale=max(tab.D_all.^2,realmin);
test.verifyLessThanOrEqual(abs(tab.D_all.^2-low.^2-high.^2),128*eps*scale);
end
