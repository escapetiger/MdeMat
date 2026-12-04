classdef TestResearchParameterEditor < matlab.unittest.TestCase
    % A research experiment uses one flat options editor and genuine omission.
    methods (Test)
        function everyCurrentOwnerPathIsVisibleWithoutInventedOverrides(test)
            catalog=mdemat.application.experiment.exampleCatalog();count=0;
            for definition=catalog
                [rows,info]=mdemat.application.experiment.parameterRows(definition);
                expected=string({definition.Parameters.Name});expected(expected=="runtime")=[];
                test.verifyEqual(sort(string(rows(:,1)).'),sort(expected),definition.Id);
                test.verifyNumElements(info,numel(expected));
                test.verifyFalse(any(startsWith(string(rows(:,1)),"research.")));
                test.verifySize(rows,[numel(expected),3]);test.verifyTrue(all(string(rows(:,3))=="default"));
                test.verifyEmpty(fieldnames(mdemat.application.experiment.parseParameterRows(definition,explicitRows(rows))));
                for item=reshape(info,1,[]),test.verifyNotEmpty(item.Label);test.verifyNotEmpty(item.Description);end
                count=count+numel(expected);
            end
            test.verifyGreaterThan(count,0);
        end
        function allDeclaredResearchSamplesRetainTheirValidatedValues(test)
            catalog=mdemat.application.experiment.exampleCatalog();count=0;
            for definition=catalog
                if definition.Id=="mergePlasmaResults",continue;end
                before=mdemat.application.experiment.validateRequest(definition.Id,definition.SampleParameters);
                rows=mdemat.application.experiment.parameterRows(definition,before.Parameters);
                parsed=mdemat.application.experiment.parseParameterRows(definition,explicitRows(rows));
                after=mdemat.application.experiment.validateRequest(definition.Id,parsed);
                test.verifyEqual(after.Parameters,before.Parameters,definition.Id);
                test.verifyEqual(after.EffectiveParameters,before.EffectiveParameters,definition.Id);
                count=count+1;
            end
            test.verifyEqual(count,30);
        end
        function sourceDefaultsAreDisplayedButRemainOmitted(test)
            definition=mdemat.application.experiment.exampleDefinition("heatExample");
            rows=mdemat.application.experiment.parameterRows(definition);
            row=find(strcmp(rows(:,1),'finalTime'),1);test.assertNotEmpty(row);
            test.verifyEqual(string(rows{row,3}),"default");test.verifyEqual(jsondecode(rows{row,2}),definition.SourceDefaults.finalTime);
            parsed=mdemat.application.experiment.parseParameterRows(definition,explicitRows(rows));
            test.verifyFalse(isfield(parsed,'finalTime'));
        end
        function explicitEmptyAndEqualDefaultsRemainDifferentFromOmission(test)
            definition=mdemat.application.experiment.exampleDefinition("transportStudy");
            before=struct('finalTime',definition.SourceDefaults.finalTime,'dt',[],'cfl',.3);
            rows=mdemat.application.experiment.parameterRows(definition,before);
            parsed=mdemat.application.experiment.parseParameterRows(definition,explicitRows(rows));
            test.verifyTrue(isfield(parsed,'dt'));test.verifyEmpty(parsed.dt);
            test.verifyEqual(parsed.finalTime,definition.SourceDefaults.finalTime);
            rows(strcmp(rows(:,1),'finalTime'),:)=[];
            parsed=mdemat.application.experiment.parseParameterRows(definition,explicitRows(rows));
            test.verifyFalse(isfield(parsed,'finalTime'));test.verifyTrue(isfield(parsed,'dt'));
        end
        function structuredRecordsAndInfiniteLimitsRoundTrip(test)
            definition=mdemat.application.experiment.exampleDefinition("plasmaReferenceStudy");
            parameters=definition.SampleParameters;parameters.tau0=[1,Inf];
            before=mdemat.application.experiment.validateRequest(definition.Id,parameters);
            rows=mdemat.application.experiment.parameterRows(definition,before.Parameters);
            row=find(strcmp(rows(:,1),'tau0'),1);test.verifySubstring(string(rows{row,2}),"""Inf""");
            parsed=mdemat.application.experiment.parseParameterRows(definition,explicitRows(rows));
            after=mdemat.application.experiment.validateRequest(definition.Id,parsed);
            test.verifyEqual(after.Parameters.tau0,[1,Inf]);
            test.verifyEqual(after.Parameters.studies,before.Parameters.studies);
            definition=mdemat.application.experiment.exampleDefinition("plasmaOrderStudy");
            rows=mdemat.application.experiment.parameterRows(definition,definition.SampleParameters);
            parsed=mdemat.application.experiment.parseParameterRows(definition,explicitRows(rows));
            test.verifyEqual(parsed.runTests,definition.SampleParameters.runTests);
        end
        function unknownKeysDuplicateRowsAndExpressionsCannotBeSubmitted(test)
            definition=mdemat.application.experiment.exampleDefinition("heatExample");
            for rows={{'finalTime','0.2','explicit';'finalTime','0.3','explicit'}, ...
                    {'finalTime','sin(1)','explicit'}, {'config.Callback','1','explicit'}, ...
                    {'finalTime','0.2'}}
                test.verifyError(@()mdemat.application.experiment.parseParameterRows(definition,rows{1}), ...
                    'mdemat:experiment:ParameterRows');
            end
        end
        function scientificValidationUsesAllEffectiveNamedOptions(test)
            definition=mdemat.application.experiment.exampleDefinition("protheroRobinsonExample");
            parsed=mdemat.application.experiment.parseParameterRows(definition,{'finalTime','-1','explicit'});
            test.verifyEqual(parsed.finalTime,-1);
            test.verifyError(@()mdemat.application.experiment.validateRequest(definition.Id,parsed), ...
                'mdemat:experiment:InvalidParameter');
            request=mdemat.application.experiment.validateRequest(definition.Id,struct('finalTime',.25));
            test.verifyEqual(request.EffectiveParameters.finalTime,.25);
        end
        function invalidNonfiniteValuesNeverBecomeDefaults(test)
            definition=mdemat.application.experiment.exampleDefinition("plasmaReferenceStudy");
            for token=["""-Inf""","""NaN"""]
                rows={'tau0',char(token),'explicit'};
                parsed=mdemat.application.experiment.parseParameterRows(definition,explicitRows(rows));
                test.verifyError(@()mdemat.application.experiment.validateRequest(definition.Id,parsed), ...
                    'mdemat:experiment:InvalidParameter');
            end
        end
        function readOnlyNamesRemainProtectedByTheActualEditor(test)
            definition=mdemat.application.experiment.exampleDefinition("heatExample");
            figure=uifigure('Visible','off');test.addTeardown(@()deleteFigure(figure));
            editor=mdemat.application.experiment.OptionEditor(figure);test.addTeardown(@()release(editor));
            editor.configure(definition);row=editor.controls("finalTime");
            test.verifyClass(row.Label,'matlab.ui.control.Label');
            row.Label.Text='Callback';editor.setValue("finalTime",.25);
            test.verifyEqual(editor.parameters().finalTime,.25);
            test.verifyError(@()editor.setValue("Callback",1),'mdemat:experiment:UnknownParameter');
            test.verifyFalse(isfield(editor.parameters(),'Callback'));
        end
    end
end
function release(value)
if isvalid(value),delete(value);end
end

function rows=explicitRows(rows)
rows=rows(string(rows(:,3))=="explicit",:);
end
function deleteFigure(value)
if isgraphics(value),delete(value);end
end
