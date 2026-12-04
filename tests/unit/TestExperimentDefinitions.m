classdef TestExperimentDefinitions < matlab.unittest.TestCase
    % Catalog coverage and the data-only boundary; no simulations are run.
    methods (Test)
        function catalogCoversEveryDeclaredUserEntrypoint(test)
            catalog=mdemat.application.experiment.exampleCatalog();
            root=mdemat.utils.environment.toolboxRoot();
            inventory=readtable(fullfile(fileparts(root),'docs','examples.csv'),TextType="string");
            names=strings(height(inventory),1);
            for k=1:height(inventory)
                [~,names(k)]=fileparts(inventory.Path(k));
            end
            test.verifyEqual(sort([catalog.Id].'),sort(names));
            test.verifyEqual(numel(unique([catalog.Id])),numel(catalog));
            test.verifyNumElements(catalog,31);
            test.verifyEqual(sort(unique([catalog.Family])), ...
                sort(["ode","elliptic","hyperbolic","parabolic","radiation","plasma"]));
            test.verifyEqual(nnz([catalog.SourceOnly]),0);
            test.verifyEqual(nnz([catalog.Role]=="postprocess"),1);
            test.verifyTrue(all([catalog.Runnable]));
            test.verifyEqual(unique([catalog.Version]),"1.0.0");
            for item=catalog
                test.verifyEqual(item.Available,isfile(item.AbsolutePath));
                test.verifyNotEmpty(item.Title);
                test.verifyNotEmpty(item.ParameterDescription);
                for field={'ScientificDescription','Equation','Purpose','Scope','Usage','SampleDescription','FamilyTitle'}
                    test.verifyGreaterThan(strlength(item.(field{1})),0);
                end
                if ~item.Available,test.verifyGreaterThan(strlength(item.UnavailableReason),0);end
            end
        end

        function declaredParametersMatchActualPublicArguments(test)
            catalog=mdemat.application.experiment.exampleCatalog();
            for item=catalog
                test.assertTrue(item.Available,'Run source-contract tests from the complete checkout.');
                source=fileread(item.AbsolutePath);
                block=regexp(source,'(?ms)^\s*arguments\s*\n(.*?)^\s*end\s*$','tokens','once');
                test.assertNotEmpty(block,char(item.Id));
                tokens=regexp(block{1},'(?m)^\s*(?:options\.)?([A-Za-z]\w*)(?=\s|\(|$)','tokens');
                declared=string(cellfun(@(x)x{1},tokens,UniformOutput=false));
                test.verifyEqual(sort(string({item.Parameters.Name})),sort(declared),char(item.Id));
            end
        end

        function defaultRequestsArePortableAndInheritTheirActualSource(test)
            catalog=mdemat.application.experiment.exampleCatalog();
            for item=catalog
                test.verifyEqual(string(jsonencode(jsondecode(item.DefaultJSON))), ...
                    string(jsonencode(item.DefaultParameters)),char(item.Id));
                if item.Role=="postprocess",continue;end
                request=mdemat.application.experiment.validateRequest(item.Id,item.DefaultJSON);
                test.verifyEmpty(fieldnames(request.Parameters),char(item.Id));
                test.verifyEmpty(fieldnames(item.DefaultParameters));test.verifyFalse(isfield(item,'DefaultPolicy'));
                test.verifyFalse(isfield(request.EffectiveParameters,'smoke'));
                test.verifyFalse(request.EffectiveParameters.plot,char(item.Id));
                test.verifyEqual(string(request.EffectiveParameters.outputDirectory),"",char(item.Id));
                test.verifyFalse(isfield(request.Parameters,'research'));test.verifyTrue(isfield(request.EffectiveParameters,'configFile'));
                test.verifyEqual(isfield(request.EffectiveParameters,'plotTimes'),item.Family~="elliptic");
                sample=mdemat.application.experiment.validateRequest(item.Id,item.SampleParameters);
                test.verifyFalse(isfield(sample.Parameters,'smoke'),char(item.Id));
            end
            for id=["ellipticStudy","diffusionStudy","manufacturedBurgersStudy"]
                definition=mdemat.application.experiment.exampleDefinition(id);
                test.verifyFalse(isfield(definition.DefaultParameters,'problem'));
            end
        end

        function partialRequestsKeepOriginalEntrypointDefaults(test)
            request=mdemat.application.experiment.validateRequest("heatExample",struct('resolution',12));
            test.verifyEqual(fieldnames(request.Parameters),{'resolution'});
            test.verifyEqual(request.Parameters.resolution,12);
            test.verifyError(@()mdemat.application.experiment.validateRequest("mergePlasmaResults",struct()), ...
                'mdemat:experiment:MissingParameter');
            test.verifyError(@()mdemat.application.experiment.exampleDefinition("pdeStudy"), ...
                'mdemat:experiment:UnknownExample');
        end

        function untypedOptionalArgumentsRetainTheirActualDefaults(test)
            for id=["burgersExample","coupledConservationExample"]
                definition=mdemat.application.experiment.exampleDefinition(id);
                names=string({definition.Parameters.Name});
                test.verifyEqual(definition.SourceDefaults.cfl,.2);
                test.verifyFalse(definition.Parameters(names=="cfl").Required);
                test.verifyFalse(definition.Parameters(names=="integrator").Required);
                request=mdemat.application.experiment.validateRequest(id,struct('cfl',.2,'integrator',[]));
                test.verifyEqual(request.Parameters.cfl,.2);
                test.verifyEmpty(request.Parameters.integrator);
                request=mdemat.application.experiment.validateRequest(id,'{"cfl":[]}');
                test.verifyEmpty(request.Parameters.cfl);
            end
            for id=["affineDiffusionExample","heatConservationStudy","porousMediumExample"]
                definition=mdemat.application.experiment.exampleDefinition(id);
                names=string({definition.Parameters.Name});
                test.verifyEmpty(definition.SourceDefaults.dt);
                test.verifyFalse(definition.Parameters(names=="dt").Required);
                test.verifyTrue(definition.Parameters(names=="dt").AllowEmpty);
                request=mdemat.application.experiment.validateRequest(id,'{"dt":[]}');
                test.verifyEmpty(request.Parameters.dt);
            end
            catalog=mdemat.application.experiment.exampleCatalog();
            actual=strings(0,1);
            for item=catalog
                for parameter=item.Parameters
                    if parameter.Required,actual(end+1,1)=item.Id+"."+parameter.Name;end %#ok<AGROW>
                end
            end
            test.verifyEqual(sort(actual),sort(["mergePlasmaResults.inputDir";"mergePlasmaResults.outputDir"]));
        end

        function directNumericTextAndLogicalInputsAreValidated(test)
            request=mdemat.application.experiment.validateRequest("poissonExample", ...
                '{"resolution":[8,6],"meshType":"unstructured","plot":false}');
            test.verifyEqual(request.Parameters.resolution,[8,6]);
            test.verifyEqual(request.Parameters.meshType,"unstructured");
            invalid={struct('resolution',[8,0]),struct('resolution',[8,6,4]), ...
                struct('resolution','4+4'),struct('meshType',"spherical"),struct('plot',1)};
            for k=1:numel(invalid)
                test.verifyError(@()mdemat.application.experiment.validateRequest("poissonExample",invalid{k}), ...
                    'mdemat:experiment:InvalidParameter');
            end
        end

        function identifiersAndDefinitionsCannotInjectAFunction(test)
            test.verifyError(@()mdemat.application.experiment.exampleDefinition("../heatExample"), ...
                'mdemat:experiment:UnknownExample');
            test.verifyError(@()mdemat.application.experiment.validateRequest("heatExample",'{broken'), ...
                'mdemat:experiment:InvalidJSON');
            forged=struct('Id',"heatExample",'Name',"delete",'AbsolutePath',"anything.m");
            request=mdemat.application.experiment.validateRequest(forged,struct());
            trusted=mdemat.application.experiment.exampleDefinition("heatExample");
            test.verifyEqual(request.Definition.AbsolutePath,trusted.AbsolutePath);
            test.verifyEqual(request.Definition.Name,"heatExample");
            test.verifyError(@()mdemat.application.experiment.validateRequest("heatExample",struct('unknown',3)), ...
                'mdemat:experiment:UnknownParameter');
        end

        function allModelAndStudyOptionsAreOwnerSpecificAndNeverExecutable(test)
            request=mdemat.application.experiment.validateRequest("heatEquationExample", ...
                '{"interiorPoints":8,"finalTime":0.02}');
            test.verifyEqual(request.Parameters.interiorPoints,8);
            request=mdemat.application.experiment.validateRequest("poissonStudy", ...
                '{"dimension":2,"resolution":[4,6]}');
            test.verifyEqual(request.Parameters.resolution,[4,6]);
            for value={struct('epsilon',1),struct('research',struct('Study',struct()))}
                test.verifyError(@()mdemat.application.experiment.validateRequest("heatEquationExample",value{1}), ...
                    'mdemat:experiment:UnknownParameter');
            end
            request=mdemat.application.experiment.validateRequest("heatEquationExample",struct('finalTime',.02));
            test.verifyEqual(request.Parameters.finalTime,.02);
            test.verifyError(@()mdemat.application.experiment.validateRequest("ellipticStudy", ...
                struct('runtime',struct('Callback',@(x)x))),'mdemat:experiment:InvalidParameter');
            test.verifyError(@()mdemat.application.experiment.validateRequest("heatExample", ...
                struct('resolution',@sin)),'mdemat:experiment:InvalidParameter');
            test.verifyError(@()mdemat.application.experiment.validateRequest("burgersExample", ...
                struct('integrator',"Rk4Integrator()")),'mdemat:experiment:InvalidParameter');
        end

        function scanControlsAreFlatAndUnknownAliasesRemainRejected(test)
            test.verifyError(@()mdemat.application.experiment.validateRequest("plasmaConvergenceStudy", ...
                struct('mu',1)),'mdemat:experiment:UnknownParameter');
            test.verifyError(@()mdemat.application.experiment.validateRequest("gaussianRadiationExample", ...
                struct('nu',6)),'mdemat:experiment:UnknownParameter');
            request=mdemat.application.experiment.validateRequest("plasmaCollisionExample",'{"tau0Levels":"Inf"}');
            test.verifyEqual(request.Parameters.tau0Levels,Inf);
            request=mdemat.application.experiment.validateRequest("plasmaCollisionExample",'{"tau0Levels":[-2,0,2]}');
            test.verifyEqual(request.Parameters.tau0Levels,[-2,0,2]);
        end

        function postprocessingRequiresRealInputAndExplicitOutput(test)
            test.verifyError(@()mdemat.application.experiment.validateRequest("mergePlasmaResults", ...
                struct('inputDir',"",'outputDir',"")), ...
                'mdemat:experiment:InvalidParameter');
            request=mdemat.application.experiment.validateRequest("mergePlasmaResults", ...
                struct('inputDir',string(tempdir),'outputDir',fullfile(string(tempdir),'mdemat-merge')));
            test.verifyEqual(string(request.Parameters.inputDir),string(tempdir));
        end
    end
end
