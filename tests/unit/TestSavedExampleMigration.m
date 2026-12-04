classdef TestSavedExampleMigration < matlab.unittest.TestCase
    % Session import preserves physical models and the old effective data.
    methods (Test)
        function namedWorkflowRenamesKeepAllIndependentOptions(test)
            old=["generalEllipticExample","generalDiffusionExample", ...
                "conservationStudy"];
            current=["anisotropicEllipticExample","affineDiffusionExample", ...
                "manufacturedBurgersStudy"];
            options=struct('resolution',8,'meshType',"unstructured",'meshSeed',9);
            for k=1:numel(old)
                [id,actual,notice]=mdemat.application.experiment.migrateSavedExample(old(k),options);
                test.verifyEqual(id,current(k));test.verifyEqual(actual,options);
                test.verifySubstring(notice,old(k));test.verifySubstring(notice,current(k));
                definition=mdemat.application.experiment.exampleDefinition(id);
                test.verifyTrue(isfile(definition.AbsolutePath));
            end
        end
        function onlyDeclaredLegacySessionsTranslateEmptyInheritance(test)
            supplied=struct('resolution',[],'degree',[],'levels',[]);
            [id,legacy]=mdemat.application.experiment.migrateSavedExample("periodicTransportStudy",supplied,true);
            test.verifyEqual(id,"transportStudy");
            test.verifyFalse(any(isfield(legacy,{'resolution','degree','levels'})));
            request=mdemat.application.experiment.validateRequest(id,legacy);
            test.verifyEqual(request.EffectiveParameters.resolution,4);
            test.verifyEqual(request.EffectiveParameters.degree,1);
            test.verifyEqual(request.EffectiveParameters.levels,3);
            for key=["resolution","degree","levels"]
                explicit=struct();explicit.(key)=[];
                test.verifyError(@()mdemat.application.experiment.migrateSavedExample( ...
                    "periodicTransportStudy",explicit),'mdemat:experiment:InvalidParameter');
            end
            [~,legacy]=mdemat.application.experiment.migrateSavedExample( ...
                "inflowTransportStudy",struct('levels',[]),true);
            test.verifyEqual(legacy.levels,5); % Original five levels differ from new default three.
            supplied.research=struct('config',struct('nx',8,'xBasisOrder',2));
            [~,legacy]=mdemat.application.experiment.migrateSavedExample("periodicTransportStudy",supplied,true);
            test.verifyEqual(legacy.resolution,8);test.verifyEqual(legacy.degree,1);
        end
        function genericBurgersRetainsTheOldHorizonAndExplicitOverrides(test)
            [id,parameters]=mdemat.application.experiment.migrateSavedExample("conservationLawExample",struct());
            test.verifyEqual(id,"burgersExample");test.verifyEqual(parameters.finalTime,.03);
            request=mdemat.application.experiment.validateRequest(id,parameters);
            test.verifyEqual(request.EffectiveParameters.finalTime,.03);
            test.verifyEqual(request.EffectiveParameters.maxBytes,128*1024^2);
            test.verifyEqual(request.EffectiveParameters.runtime,struct());
            fresh=mdemat.application.experiment.validateRequest(id,struct());
            test.verifyEqual(fresh.EffectiveParameters.finalTime,.05);
            supplied=struct('equation',"burgers",'finalTime',.01,'shock',true,'degree',0);
            [~,parameters]=mdemat.application.experiment.migrateSavedExample("conservationLawExample",supplied);
            test.verifyEqual(parameters,rmfield(supplied,'equation'));
        end
        function coupledRoutePreservesOldDimensionAndResolution(test)
            [id,parameters]=mdemat.application.experiment.migrateSavedExample("conservationLawExample", ...
                struct('equation',"linear-system",'shock',false));
            test.verifyEqual(id,"coupledConservationExample");
            request=mdemat.application.experiment.validateRequest(id,parameters);
            test.verifyEqual(request.EffectiveParameters.dimension,1);
            test.verifyEqual(request.EffectiveParameters.resolution,8);
            test.verifyEqual(request.EffectiveParameters.finalTime,.03);
            test.verifyFalse(isfield(parameters,'equation'));test.verifyFalse(isfield(parameters,'shock'));
            fresh=mdemat.application.experiment.validateRequest(id,struct());
            test.verifyEqual(fresh.EffectiveParameters.dimension,2);
            test.verifyEqual(fresh.EffectiveParameters.resolution,6);
            test.verifyError(@()mdemat.application.experiment.migrateSavedExample("conservationLawExample", ...
                struct('equation',"linear-system",'shock',true)), ...
                'mdemat:example:ConservationShock');
        end
        function potentialModelsBecomeSeparateFixedPhysicalProblems(test)
            for model=["smooth","porous-medium"]
                [id,parameters]=mdemat.application.experiment.migrateSavedExample("doublyConservativeDiffusionExample", ...
                    struct('caseName',model,'dt',[]));
                expected="heatConservationStudy";if model=="porous-medium",expected="porousMediumExample";end
                test.verifyEqual(id,expected);test.verifyFalse(isfield(parameters,'caseName'));
                request=mdemat.application.experiment.validateRequest(id,parameters);
                test.verifyEqual(request.EffectiveParameters.resolution,12);
                test.verifyEqual(request.EffectiveParameters.degree,1);
                test.verifyEqual(request.EffectiveParameters.finalTime,.01);
                test.verifyEmpty(request.EffectiveParameters.dt);
                test.verifyEmpty(request.EffectiveParameters.integrator);
            end
            [id,parameters]=mdemat.application.experiment.migrateSavedExample("doublyConservativeDiffusionExample",struct());
            test.verifyEqual(id,"heatConservationStudy");test.verifyEmpty(fieldnames(parameters));
        end
        function ambiguousPersonalFilesAreNeverOverriddenByAnInjectedDefault(test)
            for id=["conservationLawExample","doublyConservativeDiffusionExample"]
                test.verifyError(@()mdemat.application.experiment.migrateSavedExample(id, ...
                    struct('configFile',"unreviewed-personal.json")), ...
                    'mdemat:experiment:SavedExampleReview');
            end
        end
        function stationaryImportsDiscardOnlyUnusedControlsAndRejectObservationTimes(test)
            supplied=struct('resolution',4,'plotTimes',[],'finalTime',10,'dt',.1, ...
                'timeMethod',"sdirk3",'couplingExponent',2,'controlFraction',.2);
            [id,parameters,notice]=mdemat.application.experiment.migrateSavedExample("ellipticStudy",supplied);
            test.verifyEqual(id,"ellipticStudy");test.verifyEqual(parameters,struct('resolution',4));
            test.verifySubstring(notice,'unused stationary');
            for id=["poissonExample","poissonStudy", ...
                    "anisotropicEllipticExample","ellipticStudy","reactionDiffusionExample"]
                test.verifyError(@()mdemat.application.experiment.validateRequest(id,struct('plotTimes',[])), ...
                    'mdemat:experiment:UnknownParameter');
                test.verifyError(@()mdemat.application.experiment.migrateSavedExample(id,struct('plotTimes',.1)), ...
                    'mdemat:experiment:SavedExampleReview');
            end
            for key=["finalTime","dt","timeMethod","couplingExponent","controlFraction"]
                value=struct();value.(key)=supplied.(key);
                test.verifyError(@()mdemat.application.experiment.validateRequest("ellipticStudy",value), ...
                    'mdemat:experiment:UnknownParameter');
            end
        end
    end
end
