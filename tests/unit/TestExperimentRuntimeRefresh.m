classdef TestExperimentRuntimeRefresh < matlab.unittest.TestCase
    methods (Test)
        function changedOrdinaryEntrypointExecutesItsNewOmittedDefault(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            root=string(temporary.Folder);folder=fullfile(root,'examples','probe');mkdir(folder);
            [~,token]=fileparts(tempname);name="RuntimeProbe_"+string(token);
            relative="examples/probe/"+name+".m";file=fullfile(root,relative);
            writeProbe(file,name,3);test.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
            test.addTeardown(@()clearProbe(name));
            before=feval(char(name));test.assertEqual(before,3);
            [identity,~]=mdemat.application.experiment.sourceFingerprint(root,force=true);
            modified=java.io.File(char(file)).lastModified();
            writeProbe(file,name,4);
            assert(java.io.File(char(file)).setLastModified(modified));
            [~,changes]=mdemat.application.experiment.sourceFingerprint(root,identity,force=true);
            catalog=struct('Name',name,'RelativePath',relative,'AbsolutePath',file);
            refreshed=mdemat.application.experiment.refreshRuntime(catalog,changes,root);
            test.verifyFalse(refreshed.RequiresNewSession);
            test.verifyEqual(refreshed.ClearedEntrypoints,name);test.verifyEmpty(refreshed.RestartChanges);
            test.verifyEqual(feval(char(name)),4, ...
                'New saved arguments must execute, including when a caller preserves mtime and size.');
        end
        function sharedOrdinaryFunctionsAndResourcesRequireANewProcess(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);root=string(temporary.Folder);
            relative=["+mdemat/+common/runtimeSharedProbe.m";"examples/+mdematstudy/helper.m"; ...
                "+mdemat/+common/private/helper.m";"examples/plasma/config.txt"; ...
                "resources/basis/runtimeProbe.mat";"+mdemat/+common/runtimeProbe.c"; ...
                "+mdemat/+common/runtimeProbe.mexw64"];
            for item=reshape(relative,1,[]),writeText(fullfile(root,item),"before");end
            [identity,~]=mdemat.application.experiment.sourceFingerprint(root,force=true);
            for item=reshape(relative,1,[]),writeText(fullfile(root,item),"after");end
            [~,changes]=mdemat.application.experiment.sourceFingerprint(root,identity,force=true);
            catalog=struct('Name',{},'RelativePath',{},'AbsolutePath',{});
            refreshed=mdemat.application.experiment.refreshRuntime(catalog,changes,root);
            test.verifyTrue(refreshed.RequiresNewSession);test.verifyEmpty(refreshed.ClearedEntrypoints);
            test.verifyEqual(sort(refreshed.RestartChanges),sort(relative));
        end
        function metadataDescriptionsDoNotInvalidateNumericalCode(test)
            catalog=struct('Name',{},'RelativePath',{},'AbsolutePath',{});
            changes=struct('SourceChanges',"resources/experiments.json",'ClassChanges',strings(0,1), ...
                'RequiresNewSession',false,'Diagnostics',strings(0,1));
            refreshed=mdemat.application.experiment.refreshRuntime(catalog,changes);
            test.verifyFalse(refreshed.RequiresNewSession);test.verifyEmpty(refreshed.ClearedEntrypoints);
            test.verifyEmpty(refreshed.RestartChanges);
        end
        function entryIdentityAndMixedSharedChangesCannotClearOtherFunctions(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);root=string(temporary.Folder);
            name="RuntimeOwnedEntry";relative="examples/probe/"+name+".m";file=fullfile(root,relative);
            writeProbe(file,name,3);
            changes=struct('SourceChanges',[relative;"+mdemat/+common/helper.m"], ...
                'ClassChanges',strings(0,1),'RequiresNewSession',false,'Diagnostics',strings(0,1));
            catalog=struct('Name',name,'RelativePath',relative,'AbsolutePath',file);
            mixed=mdemat.application.experiment.refreshRuntime(catalog,changes,root);
            test.verifyTrue(mixed.RequiresNewSession);test.verifyEmpty(mixed.ClearedEntrypoints);
            changes.SourceChanges=relative;catalog.AbsolutePath=fullfile(root,'outside.m');
            invalid=mdemat.application.experiment.refreshRuntime(catalog,changes,root);
            test.verifyTrue(invalid.RequiresNewSession);test.verifyEmpty(invalid.ClearedEntrypoints);
            test.verifySubstring(join(invalid.Diagnostics,newline),'mdemat:experiment:EntrypointIdentity');
        end
    end
end
function writeProbe(file,name,value)
text=join(["function value="+name+"(options)";"arguments"; ...
    "options.resolution (1,1) double = "+value;"end";"value=options.resolution;";"end"],newline);
writeText(file,text);
end
function writeText(file,text)
folder=fileparts(file);if ~isfolder(folder),mkdir(folder);end
stream=fopen(file,'wb');assert(stream>=0);guard=onCleanup(@()fclose(stream));
bytes=unicode2native(char(text),'UTF-8');assert(fwrite(stream,bytes,'uint8')==numel(bytes));
end
function clearProbe(name)
clear(char(name));
end
