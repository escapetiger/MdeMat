classdef TestExperimentSourceContracts < matlab.unittest.TestCase
    % Saved source is data for the editor; inspection must not run algorithms.
    methods(Test)
        function currentEntriesExposeActualDefaultsWithoutHiddenPolicy(test)
            catalog=mdemat.application.experiment.exampleCatalog(force=true);
            test.verifyNumElements(catalog,31);
            for item=catalog
                test.verifyTrue(item.Source.Valid,char(item.Id));
                test.verifyTrue(item.Runnable,diagnostic(item.SchemaDiagnostics));
                test.verifyEqual(sort([item.Parameters.Name]),sort([item.Source.Parameters.Name]));
                test.verifyEmpty(fieldnames(item.DefaultParameters));
                test.verifyFalse(isfield(item.SourceDefaults,'smoke'));test.verifyFalse(isfield(item,'DefaultPolicy'));
                if item.Role~="postprocess"
                    test.verifyFalse(item.SourceDefaults.plot);test.verifyEqual(item.SourceDefaults.outputDirectory,"");
                    test.verifyEqual(isfield(item.SourceDefaults,'plotTimes'),item.Family~="elliptic");
                    if item.Family~="elliptic",test.verifyEmpty(item.SourceDefaults.plotTimes);end
                    request=mdemat.application.experiment.validateRequest(item.Id,item.DefaultParameters);
                    test.verifyEmpty(fieldnames(request.Parameters));
                    test.verifyEqual(request.EffectiveParameters.plot,item.SourceDefaults.plot);
                end
            end
            definition=catalog([catalog.Id]=="poissonExample");
            test.verifyEqual(definition.SourceDefaults.resolution,[24,20]);
            test.verifyEqual(definition.Parameters([definition.Parameters.Name]=="resolution").Default,[24,20]);
            test.verifyError(@()mdemat.application.experiment.validateRequest("anisotropicEllipticExample", ...
                struct('dimension',4)),'mdemat:experiment:InvalidParameter');
        end

        function literalDefaultsRespectShapesTypesCommentsAndArithmetic(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(temporary.Folder,'SourceArgumentProbe.m');
            writeSource(file,["function value=SourceArgumentProbe(options)";"arguments"; ...
                "options.count (1,1) double = 128*1024^2 % safe numeric data"; ...
                "options.bounds (1,2) double = [-1,2]"; ...
                "options.label (1,1) string = ""a%string"""; ...
                "options.methods (1,:) string = strings(1,0)"; ...
                "options.research (1,1) struct = struct()"; ...
                "options.mode (1,1) string {mustBeMember(options.mode,[""one"",""two""])} = ""one"""; ...
                "end";"value=options;";"end"]);
            source=mdemat.application.experiment.inspectExampleSource(file,force=true);
            test.assertTrue(source.Valid,diagnostic(source.Diagnostics));
            parameters=source.Parameters;
            test.verifyEqual(parameters([parameters.Name]=="count").Default,128*1024^2);
            test.verifyEqual(parameters([parameters.Name]=="bounds").Default,[-1,2]);
            test.verifyEqual(parameters([parameters.Name]=="label").Default,"a%string");
            test.verifyEqual(parameters([parameters.Name]=="methods").Default,strings(1,0));
            test.verifyEqual(parameters([parameters.Name]=="mode").Choices,["one","two"]);
            test.verifyEqual(parameters([parameters.Name]=="research").Default,struct());
        end

        function unsupportedExpressionsAndInvalidSyntaxNeverUseOldContracts(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(temporary.Folder,'SourceArgumentProbe.m');
            writeSource(file,["function value=SourceArgumentProbe(options)";"arguments"; ...
                "options.count (1,1) double = 1";"end";"value=options;";"end"]);
            before=mdemat.application.experiment.inspectExampleSource(file);
            test.assertTrue(before.Valid);
            marker=replace(string(fullfile(temporary.Folder,'must-not-exist.txt')),'\','/');
            writeSource(file,["function value=SourceArgumentProbe(options)";"arguments"; ...
                "options.payload = fopen("""+marker+""",""w"")";"end";"value=options;";"end"]);
            unsupported=mdemat.application.experiment.inspectExampleSource(file,force=true);
            test.verifyFalse(unsupported.Valid);test.verifyNotEqual(unsupported.SHA256,before.SHA256);
            test.verifyFalse(isfile(marker));test.verifyNotEmpty(unsupported.Diagnostics);
            writeSource(file,["function value=SourceArgumentProbe(options)";"arguments"; ...
                "options.count (1,1) double = [";"end";"value=options;";"end"]);
            invalid=mdemat.application.experiment.inspectExampleSource(file,force=true);
            test.verifyFalse(invalid.Valid);test.verifyNotEmpty(invalid.Diagnostics);
            test.verifyNotEqual(invalid.SHA256,before.SHA256);
            original=mdemat.application.experiment.exampleDefinition("heatExample");
            blocked=mdemat.application.experiment.reconcileExampleSchema(original,invalid);
            test.verifyFalse(blocked.Runnable);test.verifyEmpty(blocked.Parameters);
            test.verifyNotEmpty(blocked.UnavailableReason);
            base=original;
            invalidEntry=mdemat.application.experiment.reconcileExampleSchema(base,invalid);
            validSource=mdemat.application.experiment.inspectExampleSource(original.AbsolutePath);
            validEntry=mdemat.application.experiment.reconcileExampleSchema(base,validSource);
            test.verifyEqual(sort(fieldnames(invalidEntry)),sort(fieldnames(validEntry)), ...
                'Invalid sources must coexist with healthy entries in one catalog array.');
        end

        function changedSourceDefaultsAndNewParametersDoNotInventProvidedValues(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(temporary.Folder,'SourceArgumentProbe.m');
            writeSource(file,["function value=SourceArgumentProbe(options)";"arguments"; ...
                "options.resolution (1,1) double {mustBePositive} = 9"; ...
                "options.newCoefficient (1,1) double = 2";"end";"value=options;";"end"]);
            source=mdemat.application.experiment.inspectExampleSource(file,force=true);
            original=mdemat.application.experiment.exampleDefinition("heatExample");
            updated=mdemat.application.experiment.reconcileExampleSchema(original,source);
            test.verifyTrue(updated.Runnable,diagnostic(updated.SchemaDiagnostics));
            test.verifyEqual(updated.SourceDefaults.resolution,9);
            test.verifyFalse(isfield(updated.DefaultParameters,'resolution'));
            test.verifyEqual(updated.SourceDefaults.newCoefficient,2);
            test.verifyFalse(isfield(updated.DefaultParameters,'newCoefficient'));
            test.verifyFalse(isfield(updated.DefaultParameters,'dt'));
            test.verifyEqual(sort([updated.Parameters.Name]),sort(["resolution","newCoefficient"]));
            test.verifyFalse(updated.SampleAvailable);
            test.verifyNotEmpty(updated.SampleDiagnostics);
        end

        function nativeArrayDefaultsKeepTheirActualShapeContract(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(temporary.Folder,'SourceArgumentProbe.m');
            % Scalar defaults must not invent scalar-only constraints for a
            % native argument whose mathematical contract admits matrices.
            writeSource(file,["function value=SourceArgumentProbe(options)";"arguments"; ...
                "options.resolution double = [3,3]";"end";"value=options;";"end"]);
            source=mdemat.application.experiment.inspectExampleSource(file,force=true);
            test.assertTrue(source.Valid,diagnostic(source.Diagnostics));
            original=mdemat.application.experiment.exampleDefinition("anisotropicEllipticExample");
            entry=mdemat.application.experiment.reconcileExampleSchema(original,source);
            test.verifyTrue(entry.Runnable,diagnostic(entry.SchemaDiagnostics));
            test.verifyEqual(entry.Parameters.Shape,"any");
            test.verifyEqual(entry.SourceDefaults.resolution,[3,3]);
        end

        function cellMatrixDefaultsRemainOneOptionInOneRecord(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(temporary.Folder,'ownedProbe.m');
            data=fullfile(temporary.Folder,'ownedProbe.options.json');
            writeSource(file,["function value=ownedProbe(options)";"arguments"; ...
                "options.operatorA (2,2) cell";"end"; ...
                "[value,~]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);";"end"]);
            writeSource(data,'{"operatorA":[["left","right"],["right","left"]]}');
            source=mdemat.application.experiment.inspectExampleSource(file,force=true);
            test.assertTrue(source.Valid,diagnostic(source.Diagnostics));
            original=mdemat.application.experiment.exampleDefinition("anisotropicEllipticExample");
            entry=mdemat.application.experiment.reconcileExampleSchema(original,source);
            test.verifyTrue(entry.Runnable,diagnostic(entry.SchemaDiagnostics));
            test.verifySize(entry.SourceDefaults,[1,1]);
            test.verifyEqual(entry.SourceDefaults.operatorA,{'left','right';'right','left'});
            test.verifyEqual(entry.Parameters.Default,entry.SourceDefaults.operatorA);
        end

        function incompatibleDefaultKindsDoNotAbortCatalogReconciliation(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(temporary.Folder,'SourceArgumentProbe.m');
            original=mdemat.application.experiment.exampleDefinition("anisotropicEllipticExample");
            declarations=["options.method (1,1) string = struct()"; ...
                "options.plot (1,1) logical = ""invalid"""; ...
                "options.research (1,1) struct = ""invalid"""];
            for declaration=reshape(declarations,1,[])
                writeSource(file,["function value=SourceArgumentProbe(options)";"arguments"; ...
                    declaration;"end";"value=options;";"end"]);
                source=mdemat.application.experiment.inspectExampleSource(file,force=true);
                entry=mdemat.application.experiment.reconcileExampleSchema(original,source);
                test.verifyFalse(entry.Runnable,char(declaration));
                test.verifyNotEmpty(entry.SchemaDiagnostics,char(declaration));
            end
            % Exercise conversion guards independently of whether this
            % MATLAB release diagnoses an incompatible literal statically.
            valid=mdemat.application.experiment.inspectExampleSource(original.AbsolutePath);
            selected=valid.Parameters([valid.Parameters.Name]=="method");
            selected.Default=struct();valid.Parameters=selected;
            entry=mdemat.application.experiment.reconcileExampleSchema(original,valid);
            test.verifyFalse(entry.Runnable);test.verifyNotEmpty(entry.SchemaDiagnostics);
        end

        function parsedBoundsAreTheIntersectionOfAllValidators(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(temporary.Folder,'SourceArgumentProbe.m');
            writeSource(file,["function value=SourceArgumentProbe(options)";"arguments"; ...
                "options.x (1,1) double {mustBeNonnegative,mustBeGreaterThanOrEqual(options.x,-1)} = .5"; ...
                "options.y (1,1) double {mustBeGreaterThanOrEqual(options.y,1),mustBeGreaterThan(options.y,0)} = 2"; ...
                "options.z (1,1) double {mustBeLessThanOrEqual(options.z,2),mustBeLessThan(options.z,5)} = 1"; ...
                "options.w (1,1) double {mustBeGreaterThanOrEqual(options.w,1),mustBeGreaterThan(options.w,1),mustBeLessThanOrEqual(options.w,4),mustBeLessThan(options.w,4)} = 2"; ...
                "end";"value=options;";"end"]);
            source=mdemat.application.experiment.inspectExampleSource(file,force=true);
            test.assertTrue(source.Valid,diagnostic(source.Diagnostics));parameters=source.Parameters;
            x=parameters([parameters.Name]=="x");y=parameters([parameters.Name]=="y");
            z=parameters([parameters.Name]=="z");w=parameters([parameters.Name]=="w");
            test.verifyEqual(x.Minimum,0);test.verifyFalse(x.ExclusiveMinimum);
            test.verifyEqual(y.Minimum,1);test.verifyFalse(y.ExclusiveMinimum);
            test.verifyEqual(z.Maximum,2);test.verifyFalse(z.ExclusiveMaximum);
            test.verifyEqual(w.Minimum,1);test.verifyTrue(w.ExclusiveMinimum);
            test.verifyEqual(w.Maximum,4);test.verifyTrue(w.ExclusiveMaximum);
        end

        function fixedControlsRejectIncompatibleSourcesAndKeepScalarSubsets(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(temporary.Folder,'SourceArgumentProbe.m');
            original=mdemat.application.experiment.exampleDefinition("anisotropicEllipticExample");
            incompatible=["options.plot (1,1) double = 0"; ...
                "options.configFile (1,1) double = 1"; ...
                "options.meshType (1,1) double {mustBeMember(options.meshType,[1,2])} = 1"; ...
                "options.meshSeed (1,2) double = [1,2]"; ...
                "options.meshSeed (1,1) double = 4294967296"];
            for declaration=reshape(incompatible,1,[])
                writeSource(file,["function value=SourceArgumentProbe(options)";"arguments"; ...
                    declaration;"end";"value=options;";"end"]);
                source=mdemat.application.experiment.inspectExampleSource(file,force=true);
                test.assertTrue(source.Valid,diagnostic(source.Diagnostics));
                entry=mdemat.application.experiment.reconcileExampleSchema(original,source);
                test.verifyFalse(entry.Runnable,char(declaration));test.verifyNotEmpty(entry.SchemaDiagnostics);
            end
            writeSource(file,["function value=SourceArgumentProbe(options)";"arguments"; ...
                "options.meshSeed (1,:) double = 1"; ...
                "options.runtime (1,:) struct = struct()";"end";"value=options;";"end"]);
            source=mdemat.application.experiment.inspectExampleSource(file,force=true);
            test.assertTrue(source.Valid,diagnostic(source.Diagnostics));
            entry=mdemat.application.experiment.reconcileExampleSchema(original,source);
            test.verifyTrue(entry.Runnable,diagnostic(entry.SchemaDiagnostics));
            seed=entry.Parameters([entry.Parameters.Name]=="meshSeed");
            runtime=entry.Parameters([entry.Parameters.Name]=="runtime");
            test.verifyEqual(seed.Shape,"scalar");test.verifyEqual(runtime.Shape,"scalar");
            test.verifyEqual(seed.Minimum,0);test.verifyEqual(seed.Maximum,double(intmax('uint32')));
            test.verifyTrue(seed.Integer);test.verifyFalse(seed.AllowEmpty);
            test.verifyError(@()mdemat.application.experiment.validateRequest("anisotropicEllipticExample", ...
                struct('meshSeed',4294967296)),'mdemat:experiment:InvalidParameter');
        end

        function defaultDataChangesAreDetectedWithoutTimestampOrCodeChanges(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);root=string(temporary.Folder);
            mkdir(fullfile(root,'examples'));file=fullfile(root,'examples','ownedProbe.m');data=fullfile(root,'examples','ownedProbe.options.json');
            writeSource(file,["function value=ownedProbe(options)";"arguments"; ...
                "options.alpha (1,1) double {mustBeFinite}";"end"; ...
                "[value,~]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);";"end"]);
            writeSource(data,'{"alpha":1}');clock=java.io.File(char(data));test.assertTrue(clock.setLastModified(1600000000000));
            before=mdemat.application.experiment.inspectExampleSource(file);test.assertTrue(before.Valid,diagnostic(before.Diagnostics));
            [snapshot,~]=mdemat.application.experiment.sourceFingerprint(root);stat=dir(data);
            writeSource(data,'{"alpha":2}');test.assertTrue(clock.setLastModified(1600000000000));next=dir(data);
            test.verifyEqual(next.bytes,stat.bytes);test.verifyEqual(next.datenum,stat.datenum);
            after=mdemat.application.experiment.inspectExampleSource(file);
            test.verifyEqual(after.SHA256,before.SHA256);test.verifyNotEqual(after.DefaultSHA256,before.DefaultSHA256);
            test.verifyNotEqual(after.SchemaSHA256,before.SchemaSHA256);test.verifyEqual(after.Parameters.Default,2);
            [~,changes]=mdemat.application.experiment.sourceFingerprint(root,snapshot);
            test.verifyEqual(changes.SourceChanges,"examples/ownedProbe.options.json");
            catalog=struct('Name',"ownedProbe",'RelativePath',"examples/ownedProbe.m",'AbsolutePath',file,'Source',after);
            state=mdemat.application.experiment.refreshRuntime(catalog,changes,root);
            test.verifyFalse(state.RequiresNewSession);test.verifyEmpty(state.ClearedEntrypoints);test.verifyEmpty(state.RestartChanges);
        end

        function defaultDataRejectsMissingUnknownAndDuplicateFieldsWithoutExecution(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);file=fullfile(temporary.Folder,'ownedProbe.m');
            data=fullfile(temporary.Folder,'ownedProbe.options.json');
            writeSource(file,["function value=ownedProbe(options)";"arguments"; ...
                "options.alpha (1,1) double {mustBeFinite}";"end"; ...
                "[value,~]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);";"end"]);
            for value=["{}","{""alpha"":1,""alpha"":2}","{""alpha"":1,""obsolete"":2}","{""alpha-value"":1}"]
                writeSource(data,value);source=mdemat.application.experiment.inspectExampleSource(file);
                test.verifyFalse(source.Valid,char(value));test.verifyNotEmpty(source.Diagnostics);
            end
            delete(data);source=mdemat.application.experiment.inspectExampleSource(file);
            test.verifyFalse(source.Valid);test.verifySubstring(join(source.Diagnostics,newline),'missing');
        end

        function productionFunctionsConfigurationsAndNativeSourcesChangeIdentity(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            root=string(temporary.Folder);
            mkdir(fullfile(root,'+mdemat','+common'));mkdir(fullfile(root,'examples','case'));
            functionFile=fullfile(root,'+mdemat','+common','sourceProbe.m');
            configuration=fullfile(root,'examples','case','config.txt');
            native=fullfile(root,'+mdemat','+common','sourceProbe.c');
            writeSource(functionFile,["function value=sourceProbe()";"value=1;";"end"]);
            writeSource(configuration,"coefficient = 1");writeSource(native,"/* source version 1 */");
            [before,first]=mdemat.application.experiment.sourceFingerprint(root);
            test.verifyTrue(first.BaselineEstablished);
            writeSource(functionFile,["function value=sourceProbe()";"value=2;";"end"]);
            writeSource(configuration,"coefficient = 2");writeSource(native,"/* source version 2 */");
            [after,change]=mdemat.application.experiment.sourceFingerprint(root,before,force=true);
            test.verifyNotEqual(after.Stamp,before.Stamp);
            test.verifyTrue(all(ismember(["+mdemat/+common/sourceProbe.m"; ...
                "examples/case/config.txt";"+mdemat/+common/sourceProbe.c"],change.SourceChanges)));
            test.verifyFalse(change.RequiresNewSession);test.verifyNotEmpty(change.Diagnostics);
        end

        function actualCacheDetectsAddedDeletedAndForcedSameSizeEdits(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            root=string(temporary.Folder);mkdir(fullfile(root,'examples'));
            first=fullfile(root,'examples','sourceProbe.m');second=fullfile(root,'examples','addedProbe.m');
            writeSource(first,["function value=sourceProbe()";"value=1;";"end"]);
            [before,~]=mdemat.application.experiment.sourceFingerprint(root);
            [warm,change]=mdemat.application.experiment.sourceFingerprint(root,before);
            test.verifyEqual(warm.Stamp,before.Stamp);test.verifyEmpty(change.SourceChanges);
            writeSource(second,["function value=addedProbe()";"value=1;";"end"]);
            [added,change]=mdemat.application.experiment.sourceFingerprint(root,warm);
            test.verifyTrue(ismember("examples/addedProbe.m",change.SourceChanges));
            delete(second);
            [removed,change]=mdemat.application.experiment.sourceFingerprint(root,added);
            test.verifyTrue(ismember("examples/addedProbe.m",change.SourceChanges));
            test.verifyEqual(removed.Stamp,before.Stamp);
            originalBytes=dir(first);
            writeSource(first,["function value=sourceProbe()";"value=2;";"end"]);
            editedBytes=dir(first);test.verifyEqual(editedBytes.bytes,originalBytes.bytes);
            [forced,change]=mdemat.application.experiment.sourceFingerprint(root,removed,force=true);
            test.verifyNotEqual(forced.Stamp,removed.Stamp);
            test.verifyTrue(ismember("examples/sourceProbe.m",change.SourceChanges));
            [warmAgain,change]=mdemat.application.experiment.sourceFingerprint(root,forced);
            test.verifyEqual(warmAgain.Stamp,forced.Stamp);test.verifyEmpty(change.SourceChanges);
        end

        function loadedClassChangesRequireANewSessionWithoutClearingClasses(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()deleteIfValid(app));
            root=mdemat.utils.environment.toolboxRoot();
            [before,~]=mdemat.application.experiment.sourceFingerprint(root);
            path="+mdemat/+application/+experiment/ExperimentApp.m";
            match=find(string({before.Files.Path})==path,1);test.assertNotEmpty(match);
            test.assertTrue(before.Files(match).IsClass);
            before.Files(match).SHA256=string(repmat('0',1,64));
            [~,change]=mdemat.application.experiment.sourceFingerprint(root,before);
            test.verifyTrue(ismember(path,change.ClassChanges));
            test.verifyTrue(ismember(path,change.LoadedDefinitionChanges));
            test.verifyTrue(change.RequiresNewSession);
            test.verifyTrue(isvalid(app));test.verifyEqual(app.Page,"selection");
            [~,actual]=mdemat.application.experiment.sourceFingerprint(root,force=true);
            test.verifyFalse(actual.RequiresNewSession, ...
                'A synthetic previous snapshot must not contaminate the real production session.');
        end

        function externalMethodsBelongToTheirLoadedClassDirectory(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            root=string(temporary.Folder);[~,token]=fileparts(tempname);
            name="SourceOwned_"+string(token);directory=fullfile(root,'examples',"@"+name);
            mkdir(directory);
            constructor=fullfile(directory,name+".m");method=fullfile(directory,'value.m');
            writeSource(constructor,["classdef "+name+" < handle";"properties";"Value = 1";"end"; ...
                "methods";"function obj="+name+"()";"obj.Value=1;";"end";"answer=value(obj)";"end";"end"]);
            writeSource(method,["function answer=value(obj)";"answer=obj.Value;";"end"]);
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
            factory=str2func(name);owned=factory();test.addTeardown(@()deleteIfValid(owned));
            [before,~]=mdemat.application.experiment.sourceFingerprint(root);
            path="examples/@"+name+"/value.m";match=find(string({before.Files.Path})==path,1);
            test.assertNotEmpty(match);test.verifyTrue(before.Files(match).IsClass);
            before.Files(match).SHA256=string(repmat('0',1,64));
            [~,change]=mdemat.application.experiment.sourceFingerprint(root,before,force=true);
            test.verifyTrue(ismember(path,change.ClassChanges));
            test.verifyTrue(ismember(path,change.LoadedDefinitionChanges));
            test.verifyTrue(change.RequiresNewSession);test.verifyEqual(owned.Value,1);
            % A genuine edit is remembered without a caller-held snapshot.
            % The temporary class root stays separate from the real toolbox,
            % so these safety tests cannot taint later numerical tests.
            writeSource(method,["function answer=value(obj)";"answer=obj.Value+1;";"end"]);
            [~,edited]=mdemat.application.experiment.sourceFingerprint(root,force=true);
            test.verifyTrue(edited.RequiresNewSession);
            test.verifyTrue(ismember(path,edited.LoadedDefinitionChanges));
            app=mdemat.experiments(visible="off");app.close();
            reopened=mdemat.experiments(visible="off");test.addTeardown(@()deleteIfValid(reopened));
            [~,remembered]=mdemat.application.experiment.sourceFingerprint(root,force=true);
            test.verifyTrue(remembered.RequiresNewSession);
            test.verifyNotEmpty(remembered.BaselineLoadedDefinitions);
            test.verifySubstring(remembered.LoadedIdentityScope,'earlier in-memory byte identity');
            test.verifyEqual(owned.Value,1);
        end

        function refreshStateIsPlainStableAndReportsMetadataChanges(test)
            [catalog,before]=mdemat.application.experiment.refreshExampleCatalog(force=true);
            [again,after]=mdemat.application.experiment.refreshExampleCatalog(before);
            test.verifyEqual(after.Stamp,before.Stamp);test.verifyFalse(after.Changed);
            test.verifyEqual([again.Id],[catalog.Id]);
            test.verifyEqual(unique([catalog.SourceStamp]),before.Stamp);
            test.verifyTrue(mdemat.utils.base.isPlainValue(after));
            old=before;old.Stamp="earlier-source";old.Snapshot.MetadataSHA256="earlier-metadata";
            [~,change]=mdemat.application.experiment.refreshExampleCatalog(old);
            test.verifyTrue(change.Changed);
            test.verifyTrue(ismember("resources/experiments.json",change.SourceChanges));
            test.verifyNumElements(change.ChangedIds,31);
        end
    end
end

function writeSource(file,lines)
stream=fopen(file,'w','n','UTF-8');assert(stream>=0,'mdemat:test:SourceFixture','Cannot create source fixture.');
guard=onCleanup(@()fclose(stream)); %#ok<NASGU>
fprintf(stream,'%s\n',join(lines,newline));
end

function deleteIfValid(value)
if isvalid(value),delete(value);end
end

function text=diagnostic(messages)
text=char(join(["";messages(:)],newline));
end
