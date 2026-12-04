classdef TestPortableInspectionResults < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % Accepted-value import is fixed mathematical data, never solver resume.
    properties (TestParameter)
        Entry={'protheroRobinsonExample','anisotropicEllipticExample','burgersExample', ...
            'heatExample','beamRadiationExample','plasmaCollisionExample'}
    end
    methods (Test)
        function everyFamilyKeepsItsAcceptedNumericsAndViews(test,Entry)
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest(Entry,retainedParameters(Entry)));
            test.addTeardown(@()delete(owner));
            original=owner.run();
            record=mdemat.application.experiment.portableResult(original);
            restored=mdemat.application.experiment.restorePortableResult(record);
            test.verifyEqual(restored.Version,original.Version);
            test.verifyEqual(restored.Problem,original.Problem);
            test.verifyTrue(restored.Details.WorkerTransport.InspectionOnly);
            test.verifyFalse(restored.Details.WorkerTransport.ResumeSupported);
            if isa(original.State,'mdemat.custom.execution.State')
                test.verifyClass(restored.State,class(original.State));
                test.verifyEqual(restored.State.Dofs,original.State.Dofs);
                test.verifyEqual(restored.State.History,original.State.History);
                if isa(original.State,'mdemat.application.radiation.MacroMicroState')
                    at=zeros(original.State.XDisc.NDims,1);
                    test.verifyEqual(restored.State.density(at),original.State.density(at));
                elseif isa(original.State,'mdemat.application.plasma.HermiteState')||isa(original.State,'mdemat.application.plasma.ApHermiteState')
                    at=zeros(original.State.XDisc.NDims,1);
                    test.verifyEqual(plasmaDensity(restored.State,at),plasmaDensity(original.State,at));
                end
            end
            before=mdemat.application.experiment.resultPresentation(original);
            after=mdemat.application.experiment.resultPresentation(restored);
            test.verifyEqual([after.Views.Kind],[before.Views.Kind]);
            for name=reshape(string(fieldnames(original.Tables)),1,[])
                first=original.Tables.(name);second=restored.Tables.(name);
                test.verifyEqual(second.Properties.VariableNames,first.Properties.VariableNames);
                test.verifyEqual(size(second),size(first));
                for column=string(first.Properties.VariableNames)
                    test.verifyEqual(second.(column),first.(column));
                end
            end
        end
        function sparseComplexValuesAndTableMetadataRemainExact(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],4);
            accuracy=table([1;2],single([.1;.01]),'VariableNames',{'Level','Error'});
            accuracy.Properties.VariableUnits={'','L2'};accuracy.Properties.UserData=struct('Norm','Physical L2');
            source=mdemat.common.execution.exampleResult("test","inspection","structured", ...
                solution=struct('Grid',grid,'Values',sparse([1;3],[1;2],[1+2i;-3i],4,2)), ...
                tables=struct('Accuracy',accuracy));
            restored=mdemat.application.experiment.restorePortableResult( ...
                mdemat.application.experiment.portableResult(source));
            test.verifyEqual(restored.Solution.Values,source.Solution.Values);
            test.verifyTrue(issparse(restored.Solution.Values));
            test.verifyEqual(restored.Tables.Accuracy,accuracy);
            test.verifyEqual(mdemat.data.mesh.describeRepresentation(restored.Solution.Grid), ...
                mdemat.data.mesh.describeRepresentation(grid));
        end
        function callbacksCannotBeExecutedAndNamesDoNotSelectConstructors(test)
            state=mdemat.custom.execution.State();state.setDof('U',[1;2]);state.setCoefficient('source',@()error('mdemat:test:NeverInvoke','Never invoke exported code.'));
            value=mdemat.common.execution.exampleResult("test","inspection","notApplicable",state=state);
            record=mdemat.application.experiment.portableResult(value);
            restored=mdemat.application.experiment.restorePortableResult(record);
            test.verifyError(@()feval(restored.State.Coefs.source),'mdemat:experiment:InspectionOnly');
            record.Result.State.Class='java.lang.Runtime';
            test.verifyError(@()mdemat.application.experiment.restorePortableResult(record),'mdemat:experiment:PortableState');
        end
    end
end

function values=plasmaDensity(state,at)
% Same physical zero moment as plotResultView, without inventing an API.
values=state.XDisc.eval(at,state.Dofs.D(:,1));
if isa(state,'mdemat.application.plasma.ApHermiteState')
    values=state.XDisc.eval(at,state.Coefs.sqrtRhoInf).*values;
end
end

function options=retainedParameters(entry)
options=exampleTestOptions(entry,struct());
if entry=="burgersExample",options.finalTime=.03;end
end
