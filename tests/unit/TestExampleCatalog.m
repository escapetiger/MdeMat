classdef TestExampleCatalog < matlab.unittest.TestCase
    % Public example names and policy are a distribution-level user contract.
    methods (Test)
        function numericalEntriesHaveUniqueNamesAndExplicitOutputPolicy(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            examples=fullfile(root,'toolbox','examples');entries=publicEntries(examples);
            names=string({entries.name});names=erase(names,".m");
            test.verifyNumElements(entries,31);
            folders=dir(examples);folders=folders([folders.isdir]);
            publicFolders=string({folders.name});
            publicFolders=publicFolders(~startsWith(publicFolders,".")&~startsWith(publicFolders,"+"));
            test.verifyEqual(sort(publicFolders),sort(["ode","elliptic","hyperbolic","parabolic","radiation","plasma"]));
            test.verifyEqual(numel(unique(lower(names))),numel(names), ...
                'Public example names must be globally unique on all platforms.');
            for k=1:numel(entries)
                file=fullfile(entries(k).folder,entries(k).name);name=names(k);
                source=fileread(file);
                test.verifyNotEmpty(regexp(char(name),'^[a-z][A-Za-z0-9]*$','once'),file);
                test.verifyEmpty(regexp(char(name),'^ex\d','once'),file);
                declaration=regexp(source,'(?m)^function[^\r\n]*','match','once');
                test.verifyNotEmpty(regexp(declaration,['\<' char(name) '\s*\('],'once'),file);
                % This is a public postprocessor with tested mathematical
                % grouping identities, not a numerical experiment.
                if name=="mergePlasmaResults",continue;end
                test.verifyEmpty(regexp(declaration,'\[','once'),file);
                test.verifyNotEmpty(regexp(declaration,'function\s+\w+\s*=','once'),file);
                block=regexp(source,'(?ms)^arguments\s*\n(.*?)^end\>','tokens','once');
                test.assertNotEmpty(block,file);block=block{1};
                options=regexp(block,'(?m)^\s*options\.(\w+)\>','tokens');
                options=string([options{:}]);
                test.verifyTrue(all(ismember(["plot","outputDirectory","overwrite","configFile"],options)),file);
                stationary=contains(string(file),filesep+"elliptic"+filesep);
                test.verifyEqual(ismember("plotTimes",options),~stationary,file);
                for option=options
                    test.verifyNotEmpty(regexp(char(option),'^[a-z][A-Za-z0-9]*$','once'),file);
                end
                test.verifyFalse(any(ismember(options,["write","makePlots"])),file);
                definition=mdemat.application.experiment.inspectExampleSource(string(file));
                test.assertTrue(definition.Valid,join(definition.Diagnostics,newline));
                test.verifyTrue(isfile(definition.DefaultFile));
                test.verifyFalse(any(string({definition.Parameters.Name})=="research"));
                defaults=struct();for item=definition.Parameters
                    if item.HasDefault,defaults.(item.Name)=item.Default;end
                end
                test.verifyFalse(defaults.plot);test.verifyFalse(defaults.overwrite);test.verifyFalse(isfield(defaults,'smoke'));
                if ~stationary,test.verifyEmpty(defaults.plotTimes);end
                test.verifyEqual(defaults.outputDirectory,"");test.verifyEqual(defaults.configFile,"");
                test.verifyEmpty(regexp(block,'(?m)^\s*options\.\w+[^\r\n]*=','once'), ...
                    'Native options omit defaults so explicit equal values retain provenance.');
                test.verifyTrue(standardResultRoute(file,strings(1,0)), ...
                    "A numerical entry must return the common result contract: "+file);
            end
        end
        function sharedResultHasTheCompleteStableOuterContract(test)
            value=mdemat.common.execution.exampleResult("test","diagnostic","notApplicable");
            expected=["Version","Problem","Experiment","MeshType","State","Solution", ...
                "Tables","Report","Manifest","Visualization","Details"];
            test.verifyEqual(string(fieldnames(value)).',expected);
            test.verifyEqual(value.Version,'1.0.0');
        end
        function bothMeshStudyParameterAxesAreActuallyDiscovered(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            file=fullfile(root,'tests','numerical','TestMeshStudyEntrypoints.m');
            suite=matlab.unittest.TestSuite.fromFile(file);
            % Eight retained physical studies x two actual meshes, plus
            % four integration/graphics tests x the same two meshes.
            test.verifyNumElements(suite,24, ...
                'A mismatched TestParameter name must not silently exclude the mesh regression suite.');
        end
    end
end

function entries=publicEntries(root)
entries=dir(fullfile(root,'**','*.m'));keep=true(size(entries));
for k=1:numel(entries)
    folder=erase(string(entries(k).folder),string(root));parts=split(folder,filesep);
    keep(k)=~any(startsWith(parts,"+")|parts=="private");
end
entries=entries(keep);
end

function yes=standardResultRoute(file,visited)
% Resolve only direct local/private result helpers, without running a study.
if any(string(file)==visited),yes=false;return;end
visited(end+1)=string(file);source=fileread(file);
source=regexprep(source,'(?m)%[^\r\n]*','');
yes=~isempty(regexp(source,'mdemat\.common\.execution\.exampleResult\s*\(','once'));
if yes,return;end
folder=fileparts(file);candidates=[dir(fullfile(folder,'*.m'));dir(fullfile(folder,'private','*.m'))];
root=mdemat.utils.environment.toolboxRoot();
candidates=[candidates;dir(fullfile(root,'examples','+mdematstudy','*.m'))];
for k=1:numel(candidates)
    [~,name]=fileparts(candidates(k).name);
    if ~isempty(regexp(source,['\<' name '\s*\('],'once'))&& ...
            standardResultRoute(fullfile(candidates(k).folder,candidates(k).name),visited)
        yes=true;return
    end
end
end
