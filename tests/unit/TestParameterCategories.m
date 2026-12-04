classdef TestParameterCategories < matlab.unittest.TestCase
    % Categories describe scientific roles without creating new inputs.
    methods (Test)
        function everyCurrentEditablePathHasOneEnglishScientificRole(test)
            catalog=mdemat.application.experiment.exampleCatalog();groups=strings(1,0);count=0;
            for definition=catalog
                original=definition.DefaultParameters;
                [rows,info]=mdemat.application.experiment.parameterRows(definition,original);
                test.verifyEqual(reshape(string({info.Path}),[],1),string(rows(:,1)),definition.Id);
                test.verifyNumElements(info,size(rows,1));
                test.verifyFalse(any(string({info.Group})=="advanced"),definition.Id);
                groups=[groups,string({info.Group})]; %#ok<AGROW>
                for text=string({info.Description})
                    codes=double(char(text));test.verifyFalse(any(codes>=19968&codes<=40959),definition.Id);
                    test.verifyGreaterThan(strlength(text),0,definition.Id);
                end
                test.verifyEqual(definition.DefaultParameters,original,definition.Id);count=count+numel(info);
            end
            test.verifyTrue(all(ismember(groups,["general","algorithm","physics","study","display","advanced"])));
            test.verifyGreaterThan(count,0);test.verifyTrue(any(groups=="display"));
        end
        function everyCatalogPresentationFieldUsesTheEnglishWorkbenchLanguage(test)
            catalog=mdemat.application.experiment.exampleCatalog();
            fields=["Title","WorkflowTitle","EquationTitle","FamilyTitle","Description","ScientificDescription","Equation", ...
                "Purpose","Scope","Usage","SampleDescription","SolverChoices", ...
                "VisualizationDescription","ParameterDescription"];
            for definition=catalog
                for field=fields
                    text=string(definition.(field));codes=double(char(join(text,newline)));
                    test.verifyFalse(any(codes>=19968&codes<=40959),definition.Id+"."+field);
                end
                for parameter=definition.Parameters
                    role=mdemat.application.experiment.parameterInfo(definition,parameter.Name);
                    test.verifyEqual(role.Group=="advanced", ...
                        parameter.Name=="runtime",definition.Id+"."+parameter.Name);
                    for field=["Label","Description"]
                        text=string(parameter.(field));codes=double(char(join(text,newline)));
                        test.verifyFalse(any(codes>=19968&codes<=40959), ...
                            definition.Id+"."+parameter.Name+"."+field);
                    end
                end
            end
        end
        function canonicalNamesRetainTheirMathematicalRole(test)
            definition=struct();
            paths=["mu","dt","finalTime","tau0Levels","velocityBounds","domainLength", ...
                "dimension","checkpointTimes","checkpointPrefix","checkpointPostfix", ...
                "checkpointFigureName","configFile","plot","frameRate","plotTimes","runtime", ...
                "plotInterval","domainBounds","waveNumbers","dataPreset"];
            expected=["physics","algorithm","study","study","display","physics", ...
                "physics","general","general","general","general","general","display","display","display","advanced", ...
                "display","physics","physics","physics"];
            for index=1:numel(paths)
                item=mdemat.application.experiment.parameterInfo(definition,paths(index));
                test.verifyEqual(item.Group,expected(index),paths(index));test.verifyEqual(item.Path,paths(index));
                test.verifyNotEmpty(item.Label);test.verifyNotEmpty(item.Description);test.verifyNotEmpty(item.Section);
            end
            bounds=mdemat.application.experiment.parameterInfo(definition,"velocityBounds");
            test.verifySubstring(bounds.Description,"remains the real line");
        end
        function newlyDeclaredParametersAreEditableButNotGuessedToBePhysical(test)
            definition=mdemat.application.experiment.exampleDefinition("heatExample");
            template=definition.Parameters(1);template.Name="newCoefficient";
            template.Kind="double";template.Shape="scalar";template.Default=7;
            template.Description="A newly declared coefficient with an owner-defined meaning.";
            template.Label="New source value";template.Choices=[];template.AllowEmpty=false;
            definition.Parameters(end+1)=template;
            [rows,info]=mdemat.application.experiment.parameterRows(definition,struct('newCoefficient',9));
            index=find(strcmp(rows(:,1),'newCoefficient'),1);
            test.assertNotEmpty(index);test.verifyEqual(info(index).Group,"advanced");
            test.verifyEqual(info(index).Description,template.Description);
            parsed=mdemat.application.experiment.parseParameterRows(definition,rows(string(rows(:,3))=="explicit",:));
            test.verifyEqual(parsed.newCoefficient,9);
            rows(index,:)=[];
            test.verifyFalse(isfield(mdemat.application.experiment.parseParameterRows(definition,rows(string(rows(:,3))=="explicit",:)),'newCoefficient'));
        end
        function radiationCoefficientOverridesExposePlainScalarsAndModelDefaults(test)
            for id=["beamRadiationExample","gaussianRadiationExample"]
                definition=mdemat.application.experiment.exampleDefinition(id);
                for name=["absorption","source"]
                    item=definition.Parameters([definition.Parameters.Name]==name);
                    test.assertNumElements(item,1);test.verifyEqual(item.Kind,"double");
                    test.verifyEqual(item.NativeType,"");test.verifyEqual(item.Shape,"scalar");
                    test.verifyTrue(item.AllowEmpty);test.verifyEmpty(item.Default);
                    role=mdemat.application.experiment.parameterInfo(definition,name);
                    test.verifyEqual(role.Group,"physics");test.verifySubstring(role.Description,"[] retains");
                    supplied=struct();supplied.(name)=.125;
                    rows=mdemat.application.experiment.parameterRows(definition,supplied);
                    parsed=mdemat.application.experiment.parseParameterRows(definition,rows(string(rows(:,3))=="explicit",:));
                    test.verifyEqual(parsed.(name),.125);
                    index=find(strcmp(rows(:,1),name),1);rows{index,2}='[]';
                    parsed=mdemat.application.experiment.parseParameterRows(definition,rows(string(rows(:,3))=="explicit",:));
                    test.verifyTrue(isfield(parsed,name));test.verifyEmpty(parsed.(name));
                end
            end
        end
        function plasmaStudiesExposeTheirActualModelFamily(test)
            for id=["plasmaOrderStudy","plasmaReferenceStudy","plasmaTimeStudy"]
                definition=mdemat.application.experiment.exampleDefinition(id);
                item=definition.Parameters([definition.Parameters.Name]=="modelVariant");
                test.assertNumElements(item,1);test.verifyEqual(item.Choices,["ex01ldh","ex01ldi"]);
                test.verifyEqual(item.Default,"ex01ldh");
                role=mdemat.application.experiment.parameterInfo(definition,"modelVariant");
                test.verifyEqual(role.Group,"physics");test.verifySubstring(role.Description,"homogeneous");
            end
        end
        function sourceRefreshPreservesEqualExplicitValuesAndRemovedConflicts(test)
            previous=mdemat.application.experiment.exampleDefinition("heatExample");current=previous;
            index=find(string({current.Parameters.Name})=="finalTime",1);
            current.Parameters(index).Default=previous.SourceDefaults.finalTime*2;
            [values,conflicts]=mdemat.application.experiment.reconcileExampleParameters(previous,current, ...
                struct('finalTime',previous.SourceDefaults.finalTime));
            test.verifyEmpty(conflicts);test.verifyEqual(values.finalTime,previous.SourceDefaults.finalTime);
            current.Parameters(index)=[];
            [values,conflicts]=mdemat.application.experiment.reconcileExampleParameters(previous,current,values);
            test.verifyNotEmpty(conflicts);test.verifyEqual(values.finalTime,previous.SourceDefaults.finalTime);
            rows={'finalTime',jsonencode(values.finalTime),'explicit'};
            test.verifyError(@()mdemat.application.experiment.parseParameterRows(current,rows),'mdemat:experiment:ParameterRows');
            rows(1,:)=[];test.verifyEmpty(fieldnames(mdemat.application.experiment.parseParameterRows(current,rows)));
        end
        function timeAndMemoryDescriptionsKeepDistinctNumericalSemantics(test)
            definition=struct();
            horizon=mdemat.application.experiment.parameterInfo(definition,"finalTime");
            step=mdemat.application.experiment.parameterInfo(definition,"dt");
            check=mdemat.application.experiment.parameterInfo(definition,"checkpointTimes");
            budget=mdemat.application.experiment.parameterInfo(definition,"maxBytes");
            test.verifyEqual(horizon.Group,"study");test.verifyEqual(step.Group,"algorithm");
            test.verifySubstring(horizon.Description,"End time T");
            test.verifySubstring(check.Description,"checkpoints");
            test.verifySubstring(budget.Description,"work-array storage");
            test.verifySubstring(budget.Description,"bytes");
        end
        function shortHelpKeepsTheActualDomainAndResolutionConventions(test)
            for id=["poissonStudy","transportStudy","heatStudy"]
                definition=mdemat.application.experiment.exampleDefinition(id);
                names=string({definition.Parameters.Name});
                test.verifyTrue(all(ismember(["domainBounds","waveNumbers","dataPreset"],names)),id);
                test.verifyFalse(any(ismember(["domainLength","waveModes"],names)),id);
                bounds=mdemat.application.experiment.parameterInfo(definition,"domainBounds");
                wave=mdemat.application.experiment.parameterInfo(definition,"waveNumbers");
                test.verifyEqual(bounds.Group,"physics");test.verifySubstring(bounds.Description,"[a1,b1");
                test.verifyEqual(wave.Group,"physics");test.verifySubstring(wave.Description,"radians per unit length");
                test.verifyNotEqual(bounds.Label,"domainBounds");test.verifyNotEqual(wave.Label,"waveNumbers");
            end
            for id=["beamRadiationExample","gaussianRadiationExample","radiationConvergenceStudy"]
                definition=mdemat.application.experiment.exampleDefinition(id);
                role=mdemat.application.experiment.parameterInfo(definition,"domainLength");
                test.verifySubstring(role.Label,"half-width",id);
                test.verifySubstring(role.Description,"[-L,L]",id);
            end
            for id="isotropicInflowExample"
                definition=mdemat.application.experiment.exampleDefinition(id);
                role=mdemat.application.experiment.parameterInfo(definition,"domainLength");
                test.verifySubstring(role.Description,"[0,L]",id);
            end
            definition=mdemat.application.experiment.exampleDefinition("plasmaTimeStudy");
            role=mdemat.application.experiment.parameterInfo(definition,"resolution");
            test.verifySubstring(role.Description,"nx/2 cells");
            definition=mdemat.application.experiment.exampleDefinition("plasmaOrderStudy");
            role=mdemat.application.experiment.parameterInfo(definition,"density");
            test.verifyEqual(role.Group,"study");
            test.verifySubstring(role.Description,"quadrature points per cell");
        end
        function newlyDeclaredKnownControlsUseTheSharedHumanReadableLabels(test)
            definition=mdemat.application.experiment.exampleDefinition("heatExample");
            index=find(string({definition.Parameters.Name})=="plotInterval",1);
            test.assertNotEmpty(index);
            common=mdemat.application.experiment.parameterInfo(struct(),"plotInterval");
            test.verifyEqual(definition.Parameters(index).Label,common.Label);
            test.verifyNotEqual(definition.Parameters(index).Label,"plotInterval");
        end
        function builtinHelpIsShortAndHasNoGenericContractParagraphs(test)
            catalog=mdemat.application.experiment.exampleCatalog();
            for definition=catalog
                for parameter=definition.Parameters
                    info=mdemat.application.experiment.parameterInfo(definition,parameter.Name);
                    test.verifyLessThanOrEqual(strlength(info.Description),160,definition.Id+"."+parameter.Name);
                    test.verifyFalse(any(contains(lower(info.Description), ...
                        ["original contract","authoritative","owner-defined","declared option;"])), ...
                        definition.Id+"."+parameter.Name);
                    test.verifyGreaterThan(strlength(info.Label),0);
                end
            end
        end
        function plainUntypedAlternativesSurviveChangedSourceDefaults(test)
            definition=mdemat.application.experiment.exampleDefinition("burgersExample");
            source=definition.Source;
            index=find(string({source.Parameters.Name})=="integrator",1);
            test.assertEqual(source.Parameters(index).Type,"");
            source.Parameters(index).Default="sdirk2";
            source.Parameters(index).DefaultText=string(jsonencode("sdirk2"));
            changed=mdemat.application.experiment.reconcileExampleSchema(definition,source);
            item=changed.Parameters([changed.Parameters.Name]=="integrator");
            test.verifyEqual(item.Kind,"string");test.verifyEqual(item.NativeType,"");
            test.verifyEqual(item.Default,"sdirk2");test.verifyTrue(item.AllowEmpty);
            supplied=mdemat.application.experiment.parseParameterRows(changed,{'integrator','[]','explicit'});
            test.verifyTrue(isfield(supplied,'integrator'));test.verifyEmpty(supplied.integrator);
            for id=["beamRadiationExample","gaussianRadiationExample"]
                definition=mdemat.application.experiment.exampleDefinition(id);
                source=definition.Source;
                for key=["absorption","source"]
                    index=find(string({source.Parameters.Name})==key,1);
                    source.Parameters(index).Default=.125;
                    source.Parameters(index).DefaultText="0.125";
                end
                changed=mdemat.application.experiment.reconcileExampleSchema(definition,source);
                for key=["absorption","source"]
                    item=changed.Parameters([changed.Parameters.Name]==key);
                    test.verifyEqual(item.Kind,"double");test.verifyEqual(item.NativeType,"");
                    test.verifyEqual(item.Default,.125);test.verifyTrue(item.AllowEmpty);
                end
            end
        end
    end
end
