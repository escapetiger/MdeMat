classdef TestKineticExampleOptions < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % One public options record drives both defaults and real model data.
    methods (TestClassSetup)
        function examples(test)
            root=mdemat.utils.environment.projectRoot();
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','plasma')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','radiation')));
        end
    end
    methods (Test)
        function personalizedValuesAreOverlaidByExplicitDefaultsBeforeEquilibrium(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(folder.Folder,'personal.json');
            values=struct('temperature',2,'amplitude',0,'domainLength',6, ...
                'resolution',4,'modes',4,'finalTime',0);
            stream=fopen(file,'w');fwrite(stream,jsonencode(values),'char');fclose(stream);
            % The personal file owns its initial-time and spatial values.
            result=plasmaTimeStudy(configFile=file,temperature=1,dtList=.002, ...
                verbosity=0,checkpointTimes=[]);
            test.verifyEqual(result.State.History.time(end),0);
            test.verifyEqual(result.State.Coefs.T0,1);
            test.verifyEqual(reshape(result.State.XDisc.Mesh.BBox,1,[]),[0,6]);
            test.verifyEqual(result.State.Dofs.D(:,1),ones(result.State.XDisc.NGlobalDofs,1),'AbsTol',5e-13);
            test.verifyEqual(result.State.Dofs.D(:,2:end),zeros(result.State.XDisc.NGlobalDofs,3),'AbsTol',5e-13);
            info=result.Details.Options;
            test.verifyEqual(info.Effective.temperature,1);
            test.verifyEqual(info.FileValues.temperature,2);
            test.verifyTrue(ismember("temperature",string(info.ExplicitKeys)));
            test.verifyEqual(strlength(string(info.FileSHA256)),64);
            test.verifyFalse(isfield(info,'AppliedPolicy'));
            test.verifyEmpty(fieldnames(result.Manifest));
        end
        function incompatibleTemporalFactorsFailBeforeNumericalConstruction(test)
            figures=findall(groot,'Type','figure');
            args=namedargs2cell(exampleTestOptions("plasmaTimeStudy",struct('integrators',"be",'splitting',"strang")));
            test.verifyError(@()plasmaTimeStudy(args{:}), ...
                'mdemat:example:IntegratorLayout');
            test.verifyEqual(findall(groot,'Type','figure'),figures);
        end
        function radiationDimensionRebuildsAngularMeasureAndPhysicalBounds(test)
            args=namedargs2cell(exampleTestOptions("gaussianRadiationExample",struct('dimension',1,'domainLength',2)));
            result=gaussianRadiationExample(args{:});
            config=result.Details.Cases{1}.Config;
            test.verifyEqual(config.nDims,1);test.verifyEqual(config.E,.5);
            test.verifyEqual(config.xBBox,[-2,2]);
            test.verifyEqual(result.State.NVMicroDofs,2);
            test.verifyTrue(all(isfinite(result.State.Dofs.F),'all'));
            test.verifyFalse(isfield(result.Details.Options,'AppliedPolicy'));
        end
        function explicitRadiationReferenceControlsRetainTheirActualShortCase(test)
            entries={@gaussianRadiationExample,@beamRadiationExample};
            for index=1:numel(entries)
                args=namedargs2cell(exampleTestOptions(string(func2str(entries{index})),struct( ...
                    'reference',true,'numeric',false,'referenceResolution',[3,2],'referenceDt',.00025, ...
                    'referenceDegree',0,'referenceMacroModes',3,'referenceMicroOrdinates',6, ...
                    'referenceIntegrator',"be",'finalTime',.0005,'verbosity',0)));
                result=entries{index}(args{:});
                test.verifyNumElements(result.Details.Cases,1);
                config=result.Details.Cases{1}.Config;
                test.verifyEqual(config.nx,[3,2]);test.verifyEqual(config.dt,.00025);
                test.verifyEqual(config.xBasisOrder,1);
                test.verifyEqual(config.nu,3);test.verifyEqual(config.nv,6);
                test.verifyEqual(result.State.XDisc.NLocalDofs,1);
                test.verifyEqual(result.State.NVMicroDofs,6);
                test.verifyEqual(result.State.History.time(end),.0005,'AbsTol',2e-15);
                % The full model run publishes its real ProgressMonitor report.
                test.verifyEqual(result.Report.AcceptedStep,2);
                test.verifyEqual(result.Details.Cases{1}.Result.RunReport.AcceptedStep,2);
                test.verifyTrue(all(isfinite(result.State.Dofs.F),'all'));
                test.verifyFalse(isfield(result.Details.Options,'AppliedPolicy'));
                test.verifyEmpty(fieldnames(result.Manifest));test.verifyEmpty(result.Visualization);
            end
        end
        function nonnestedReferenceUsesThePhysicalUnionComparison(test)
            studies=struct('name','space','nx',[4,8],'nModes',[4,4]);
            result=plasmaReferenceStudy(meshType="unstructured",meshSeed=3, ...
                tau0=10,referenceNx=12,referenceModes=4,referenceCheck=true, ...
                studies=studies,splitMode=2,density=2,reuseReference=false, ...
                finalTime=0,dt=.001,cfl=[],verbosity=0);
            test.verifyNotEmpty(result.Tables.Study1);
            test.verifyEqual(result.State.History.time(end),0);
            test.verifyTrue(all(isfinite(result.State.Dofs.D),'all'));
            test.verifyEqual(result.Details.Options.Effective.referenceNx,12);
        end
        function explicitScanKeepsTheDeclaredTimeHorizon(test)
            args=namedargs2cell(exampleTestOptions("plasmaTimeStudy",struct( ...
                'resolution',4,'modes',4,'finalTime',.004,'dtList',[.002,.001],'verbosity',0)));
            result=plasmaTimeStudy(args{:});
            test.verifyEqual(result.State.History.time(end),.004,'AbsTol',2e-15);
            test.verifyFalse(isfield(result.Details.Options,'AppliedPolicy'));
            test.verifyEqual(result.Details.Options.Effective.dtList,[.002,.001]);
            test.verifyEqual(result.Tables.Result.dt,[.002;.001]);
            test.verifyEmpty(fieldnames(result.Manifest));test.verifyEmpty(result.Visualization);
        end
        function observationEndpointRoundoffIsNormalizedBeforeOrdering(test)
            finalTime=.002;
            args=namedargs2cell(exampleTestOptions("gaussianRadiationExample",struct( ...
                'finalTime',finalTime,'checkpointTimes',finalTime+eps(finalTime), ...
                'plotTimes',finalTime-eps(finalTime))));
            result=gaussianRadiationExample(args{:});
            test.verifyEqual(result.Details.Options.Effective.checkpointTimes,finalTime);
            test.verifyEqual(result.Details.Options.Effective.plotTimes,finalTime);
            args=namedargs2cell(exampleTestOptions("gaussianRadiationExample",struct( ...
                'finalTime',finalTime,'plotTimes',[finalTime-eps(finalTime),finalTime+eps(finalTime)])));
            test.verifyError(@()gaussianRadiationExample(args{:}), ...
                'mdemat:example:ObservationTimes');
            args=namedargs2cell(exampleTestOptions("plasmaTimeStudy",struct('finalTime',0,'plotTimes',eps(0))));
            result=plasmaTimeStudy(args{:});
            % Future observations remain unreached; they cannot borrow a
            % zero-time tolerance or extend the numerical integration.
            test.verifyEqual(result.State.AcceptedTime,0);
            test.verifyEqual(result.Details.Options.Effective.plotTimes,eps(0));
            plan=mdemat.application.experiment.observationPlan(result.Details.Options.Effective);
            test.verifyEqual(plan.RequestedTimes,eps(0));
            test.verifyEqual(plan.UnreachedTimes,eps(0));
        end
        function radiationCoefficientOverridesRetainTheirActualPhysicalMeaning(test)
            args=namedargs2cell(exampleTestOptions("gaussianRadiationExample",struct( ...
                'reference',false,'numeric',true,'dimension',1,'resolution',4,'orders',2,'velocityPairs',[1,2], ...
                'finalTime',0,'dt',.001,'source',.25,'absorption',.5,'verbosity',0)));
            result=gaussianRadiationExample(args{:});
            config=result.Details.Cases{1}.Config;
            test.verifyEqual(config.source,.25);test.verifyEqual(config.absorption,.5);
            test.verifyTrue(all(isfinite(result.State.Dofs.F),'all'));
            test.verifyError(@()gaussianRadiationExample(source=.25), ...
                'mdemat:example:ModifiedReference');
            test.verifyError(@()beamRadiationExample(absorption=.5), ...
                'mdemat:example:ModifiedReference');
        end
        function customTimeCheckpointNamesKeepDistinctActualCases(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            result=plasmaTimeStudy(resolution=4,modes=4,finalTime=.001, ...
                dtList=.001,amplitude=0,verbosity=0,checkpointTimes=.001, ...
                checkpointPrefix="trial",checkpointPostfix="values", ...
                checkpointFigureName="field",outputDirectory=string(folder.Folder));
            files=dir(fullfile(folder.Folder,'case_*','trial_state_values_step*.mat'));
            test.verifyNumElements(files,2);
            test.verifyNumElements(unique(string({files.folder})),2);
            test.verifyEqual(result.State.History.time(end),.001,'AbsTol',2e-15);
            test.verifyEqual(result.Details.Options.Effective.checkpointPrefix,"trial");
        end
        function radiationConvergenceUsesExplicitTimeCheckpoints(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            result=radiationConvergenceStudy(dimension=1,resolution=4,orders=1,levels=1, ...
                macroModes=1,microOrdinates=2,epsilon=1,finalTime=.001,dt=.001,cfl=[], ...
                verbosity=0,checkpointTimes=.001,checkpointPrefix="radiation", ...
                checkpointPostfix="accepted",outputDirectory=string(folder.Folder));
            files=dir(fullfile(folder.Folder,'structured','seed0','case_*', ...
                'radiation_state_accepted_step*.mat'));
            test.verifyNumElements(files,1);
            test.verifyEqual(result.Details.Options.Effective.checkpointTimes,.001);
        end
        function timeStudyBuildsTheInhomogeneousPoissonEquilibrium(test)
            args=namedargs2cell(exampleTestOptions("plasmaTimeStudy",struct( ...
                'modelVariant',"ex01ldi",'domainLength',2,'temperature',1.7,'amplitude',0,'finalTime',0)));
            result=plasmaTimeStudy(args{:});
            test.verifyInhomogeneousEquilibrium(result,2,1.7);
        end
        function orderStudyBuildsTheInhomogeneousPoissonEquilibrium(test)
            args=namedargs2cell(exampleTestOptions("plasmaOrderStudy",struct( ...
                'modelVariant',"ex01ldi",'domainLength',2,'temperature',1.7,'amplitude',0,'finalTime',0)));
            result=plasmaOrderStudy(args{:});
            test.verifyInhomogeneousEquilibrium(result,2,1.7);
        end
        function referenceStudyBuildsTheInhomogeneousPoissonEquilibrium(test)
            args=namedargs2cell(exampleTestOptions("plasmaReferenceStudy",struct( ...
                'modelVariant',"ex01ldi",'domainLength',2,'temperature',1.7,'amplitude',0,'finalTime',0)));
            result=plasmaReferenceStudy(args{:});
            test.verifyInhomogeneousEquilibrium(result,2,1.7);
        end
    end
    methods (Access=private)
        function verifyInhomogeneousEquilibrium(test,result,L,temperature)
            state=result.State;space=state.XDisc;kappa=pi/L;
            test.verifyEqual(result.Details.Options.Effective.modelVariant,"ex01ldi");
            test.verifyEqual(reshape(space.Mesh.BBox,1,[]),[-L,L]);
            test.verifyEqual(state.Coefs.T0,temperature);
            test.verifyEqual(state.Coefs.phiInf,space.fit(@(x).2*sin(kappa*x)),'AbsTol',3e-14);
            test.verifyGreaterThan(norm(state.Coefs.phiInf,Inf),.05);
            normalization=2*L/integral(@(x)exp(-.2*sin(kappa*x)/temperature),-L,L);
            ion=@(x)normalization*exp(-.2*sin(kappa*x)/temperature)-.2*kappa^2*sin(kappa*x);
            test.verifyEqual(state.Coefs.rhoi,space.fit(ion),'AbsTol',3e-13);
            test.verifyEqual(state.Dofs.D(:,1),state.Coefs.sqrtRhoInf,'AbsTol',3e-13);
            test.verifyLessThan(norm(state.Dofs.Psi,Inf),3e-12);
            test.verifyLessThan(norm(state.Dofs.Q,Inf),3e-12);
            test.verifyEqual(state.History.time(end),0);
        end
    end
end
