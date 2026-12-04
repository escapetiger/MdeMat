classdef TestUtilityStudyModes < matlab.unittest.TestCase
    % Exercise normal numerical, graphics and write paths with explicit
    % bounded Research parameters. Smoke is a separate nonwriting contract.
    properties (TestParameter)
        entry = {'ode/protheroRobinsonExample','ode/heatEquationExample', ...
            'ode/protheroRobinsonConvergenceStudy','ode/vanDerPolExample', ...
            'ode/stabilityRegionExample','ode/stageInheritanceExample', ...
            'geometry/graphVisualizationExample','geometry/separableGraphExample', ...
            'geometry/triangulationExample','geometry/distMeshExample'}
        geometryEntry = {'graphVisualizationExample','separableGraphExample', ...
            'triangulationExample','distMeshExample'}
    end
    methods (Test)
        function boundedNormalStudyActuallyPlotsAndWrites(test,entry)
            [factory,name]=entryFactory(test,entry);
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            destination=fullfile(temporary.Folder,'normal-study');
            before=findall(groot,'Type','figure');
            visible=get(groot,'DefaultFigureVisible');
            test.addTeardown(@() set(groot,'DefaultFigureVisible',visible));
            test.addTeardown(@() deleteCreated(before));
            set(groot,'DefaultFigureVisible','off');
            sentinel=figure('Visible','off','Name','Caller-owned figure');
            randomState=rng;
            study=boundedParameters(name);
            publicStudy=struct();
            for key=fieldnames(study).'
                k=key{1};publicStudy.([lower(k(1)),k(2:end)])=study.(k);
            end
            if ismember(string(name),["protheroRobinsonExample","heatEquationExample", ...
                    "protheroRobinsonConvergenceStudy","vanDerPolExample"])
                args=namedargs2cell(publicStudy);
                result=factory(args{:},plot=true,verbose=false,outputDirectory=destination);
            else
                result=factory(research=struct('study',publicStudy),plot=true,verbose=false, ...
                    outputDirectory=destination);
            end
            test.verifyTrue(isgraphics(sentinel));
            test.verifyEqual(get(groot,'CurrentFigure'),sentinel);
            test.verifyEqual(rng,randomState);
            test.verifyGreaterThan(numel(findall(groot,'Type','figure')),numel(before)+1);
            test.verifyTrue(isfile(result.Manifest.ManifestFile));
            restored=mdemat.utils.io.readTables(result.Manifest.ManifestFile);
            test.verifyEqual(restored,result.Tables);
            if isfield(result.Details,'finalTime')
                test.verifyEqual(result.Details.finalTime,study.FinalTime);
                if ~isfield(result.Details,'times')
                    % Convergence studies return each method's step scan.
                elseif iscell(result.Details.times)
                    test.verifyEqual(cellfun(@(t)t(end),result.Details.times), ...
                        study.FinalTime*ones(size(result.Details.times)),AbsTol=2e-15);
                else
                    test.verifyEqual(result.Details.times(end),study.FinalTime,AbsTol=2e-15);
                end
            end
            if strcmp(name,'triangulationExample')
                test.verifyEqual(result.Details.mesh.NElements,2*prod(study.Resolution));
                test.verifyEqual(result.Details.physicalArea,1,AbsTol=2e-14);
            elseif strcmp(name,'stageInheritanceExample')
                h=result.Details.stepSize;
                test.verifyEqual(result.Details.custom,(1+h*sin(h))/(1-result.Details.lambda*h),AbsTol=2e-14);
            end
        end

        function geometrySmokeRetainsNumericsWithoutUserOutput(test,geometryEntry)
            factory=entryFactory(test,['geometry/',geometryEntry]);
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            destination=fullfile(temporary.Folder,'must-not-exist');
            before=findall(groot,'Type','figure');
            randomState=rng;
            result=factory(smoke=true,outputDirectory=destination);
            test.verifyEqual(findall(groot,'Type','figure'),before);
            test.verifyEqual(rng,randomState);
            test.verifyFalse(isfolder(destination));
            test.verifyEmpty(fieldnames(result.Manifest));
            test.verifyNotEmpty(fieldnames(result.Tables));
        end

        function researchRejectsUnknownKeysAndSmokeConflictsBeforeSideEffects(test)
            factory=entryFactory(test,'ode/stageInheritanceExample');
            before=findall(groot,'Type','figure');
            test.verifyError(@() factory(smoke=true,research=struct('study',struct('finalTime',1))), ...
                'mdemat:execution:ResearchSmokeConflict');
            test.verifyError(@() factory(research=struct('study',struct('unknown',1))), ...
                'mdemat:execution:ResearchOptions');
            test.verifyError(@() factory(research=struct('config',struct('fakeConfig',1))), ...
                'mdemat:execution:ResearchOptions');
            test.verifyEqual(findall(groot,'Type','figure'),before);
        end
    end
end

function [factory,name]=entryFactory(test,entry)
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
source=migratedEntrySource(root,entry);
[folder,name]=fileparts(source);
test.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
factory=str2func(name);
test.assertEqual(which(name),[source,'.m']);
end

function study=boundedParameters(name)
switch name
    case 'protheroRobinsonExample'
        study=struct('FinalTime',0.021,'ImplicitStep',0.002,'ExplicitStep',0.002, ...
            'ImexStep',0.002,'SplittingStep',0.002);
    case 'heatEquationExample'
        study=struct('InteriorPoints',8,'FinalTime',0.0043,'ImplicitStep',0.002, ...
            'ExplicitStep',0.0005,'ImexStep',0.002);
    case 'protheroRobinsonConvergenceStudy'
        study=struct('FinalTime',0.04,'ImplicitSteps',[0.01,0.005,0.0025], ...
            'ExplicitSteps',[0.01,0.005,0.0025],'ImexSteps',[0.01,0.005,0.0025], ...
            'SplittingSteps',[0.01,0.005,0.0025]);
    case 'vanDerPolExample'
        study=struct('FinalTime',0.041,'ImplicitStep',0.005,'ExplicitStep',0.002,'ImexStep',0.004);
    case 'stabilityRegionExample'
        study=struct('GridPoints',11,'FinalTime',0.025,'TestStep',0.01);
    case 'stageInheritanceExample'
        study=struct('FinalTime',0.04,'StepSize',0.01,'CustomStep',0.005,'TimeSteps',[0.02,0.01,0.005]);
    case 'graphVisualizationExample'
        study=struct('RandomVertices',8,'SphereZenithCount',4,'SphereAzimuthCount',6);
    case 'separableGraphExample'
        study=struct('MemoryVertices',8);
    case 'triangulationExample'
        study=struct('Resolution',[2,3]);
    case 'distMeshExample'
        study=struct('ElementSize',0.25);
end
end

function deleteCreated(before)
delete(setdiff(findall(groot,'Type','figure'),before));
end

function source=migratedEntrySource(root,entry)
[family,name]=fileparts(entry);
if strcmp(name,'heatEquationExample')
    source=fullfile(root,'toolbox','examples','parabolic',name);
elseif ismember(string(name),["stageInheritanceExample","stabilityRegionExample"])
    source=fullfile(root,'tests','helpers','methodDemos','ode',name);
elseif strcmp(family,'geometry')
    source=fullfile(root,'tests','helpers','methodDemos','geometry',name);
else
    source=fullfile(root,'toolbox','examples',family,name);
end
end
