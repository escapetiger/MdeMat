classdef TestUnifiedBoundaryStudies < matlab.unittest.TestCase
    % Boundary choices preserve physical data and the retained research cases.
    methods (TestClassSetup)
        function examples(test)
            root=mdemat.utils.environment.toolboxRoot();
            for family=["", "elliptic", "hyperbolic", "parabolic"]
                test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples',family)));
            end
        end
    end
    methods (Test)
        function boundarySelectionDoesNotChangeDefaultPhysicalData(test)
            item=struct('dimension',2,'domainBounds',[],'waveNumbers',[], ...
                'dataPreset',"harmonic",'boundary',"periodic");
            invalid=item;invalid.waveNumbers=eps;
            test.verifyError(@()mdematstudy.waveData(invalid),'mdemat:example:PeriodicReference');
            periodic=mdematstudy.waveData(item);item.boundary="dirichlet";
            dirichlet=mdematstudy.waveData(item);
            test.verifyEqual(periodic.Bounds,[-1,1,-1,1]);
            test.verifyEqual(dirichlet.Bounds,periodic.Bounds);
            test.verifyEqual(dirichlet.WaveNumbers,periodic.WaveNumbers);
            test.verifyEqual(periodic.WaveNumbers,[pi,pi]);
            data=cell(1,2);boundaries=["periodic","dirichlet"];
            for k=1:2
                result=heatStudy(dimension=2,resolution=2,degree=1,levels=1, ...
                    finalTime=.002,dt=.001,cfl=[],boundary=boundaries(k),verbose=0);
                keys=fieldnames(result.Tables);
                data{k}=result.Tables.(keys{1}).Properties.UserData.ModelConfiguration.values;
                test.verifyEqual(result.Details.PhysicalData.Bounds,[-1,1,-1,1]);
                test.verifyEqual(result.Details.PhysicalData.WaveNumbers,[pi,pi]);
                test.verifyEqual(result.State.AcceptedTime,.002,AbsTol=eps);
            end
            test.verifyEqual(data{1}.diffusion,[.05,-.02;-.02,.05]);
            test.verifyEqual(data{2}.diffusion,data{1}.diffusion);
        end
        function explicitBoundsAndWavesReachTheActualTransportState(test)
            for boundary=["periodic","inflow"]
                result=transportStudy(experiment="simulation",dimension=2, ...
                    domainBounds=[0,1,0,2],waveNumbers=[2*pi,pi],boundary=boundary, ...
                    resolution=[2,2],degree=1,levels=4,finalTime=.002,dt=.001,cfl=[], ...
                    integrator="be",verbose=0);
                test.verifyEqual(result.Details.PhysicalData.Bounds,[0,1,0,2]);
                test.verifyEqual(result.Details.PhysicalData.WaveNumbers,[2*pi,pi]);
                test.verifyEqual(result.Report.RequestedLevels,1);
                test.verifyEqual(result.Report.ActualSolves,1);
                test.verifyEqual(result.Experiment,"simulation");
                test.verifyEqual(result.Report.ScientificStatus,"SINGLE_CASE_MEASURED");
                test.verifyEqual(result.State.AcceptedTime,.002,AbsTol=eps);
                test.verifyTrue(all(isfinite(result.State.Dofs.U),'all'));
            end
        end
        function restDataKeepInterlevelMeaningAndRejectUnusedAmplitude(test)
            test.verifyError(@()heatStudy(dataPreset="rest",amplitude=[1,1]), ...
                'mdemat:example:DataPreset');
            result=heatStudy(dataPreset="rest",boundary="dirichlet",experiment="simulation", ...
                resolution=4,degree=1,levels=4,finalTime=.002,dt=.001,cfl=[],verbose=0);
            test.verifyEqual(result.Report.RequestedLevels,1);
            test.verifyEqual(result.Report.ActualSolves,2);
            test.verifyEqual(result.Report.ScientificStatus,"SINGLE_CASE_SELF_COMPARISON");
            keys=fieldnames(result.Tables);
            test.verifySubstring(result.Tables.(keys{1}).Properties.UserData.Interpretation,'interlevel');
            test.verifyEqual(result.Details.PhysicalData.WaveNumbers,[]);
        end
        function originalRecipesPreserveTheirBoundsAndDerivedTensor(test)
            original=["periodicPoissonStudy","dirichletPoissonStudy", ...
                "periodicTransportStudy","inflowTransportStudy","discontinuousTransportStudy", ...
                "periodicDiffusionStudy","dirichletDiffusionStudy","boundaryDrivenDiffusionStudy"];
            for name=original
                L=.75;if name=="discontinuousTransportStudy",L=1;end
                [target,values]=mdemat.application.experiment.migrateSavedExample(name, ...
                    struct('dimension',2,'domainLength',L));
                symmetric=ismember(name,["periodicPoissonStudy","periodicTransportStudy","periodicDiffusionStudy"]);
                expected=[0,L,0,L];if symmetric,expected=[-L,L,-L,L];end
                test.verifyEqual(values.domainBounds,expected,char(name));
                test.verifyFalse(isfield(values,'domainLength'));test.verifyFalse(isfield(values,'waveModes'));
                test.verifyTrue(ismember(target,["poissonStudy","transportStudy","heatStudy"]));
                request=mdemat.application.experiment.validateRequest(target,values);
                test.verifyEqual(request.EffectiveParameters.domainBounds,expected);
                if name=="dirichletDiffusionStudy"
                    test.verifyEqual(values.diffusion,[.06,.015;.015,.07]);
                end
            end
        end
        function oldBoundaryDrivenAliasRetainsItsPhysicalAndStudyDefaults(test)
            [id,values]=mdemat.application.experiment.migrateSavedExample("timeDependentDiffusionStudy", ...
                struct('resolution',8,'meshType',"unstructured",'meshSeed',9));
            test.verifyEqual(id,"heatStudy");test.verifyEqual(values.dataPreset,"rest");
            test.verifyEqual(values.boundary,"dirichlet");test.verifyEqual(values.domainBounds,[0,1]);
            test.verifyEqual(values.resolution,8);test.verifyEqual(values.meshType,"unstructured");
            test.verifyEqual(values.meshSeed,9);test.verifyEqual(values.diffusion,.1);
            test.verifyEqual(values.levels,5);test.verifyEqual(values.finalTime,.5);
        end
    end
end
