classdef TestExampleOptions < matlab.unittest.TestCase
    % One options contract distinguishes inheritance from explicit values.
    methods (Test)
        function fileIsBetweenDefaultsAndExplicitValuesIncludingEqualDefaults(test)
            [entry,folder]=fixture(test);
            file=writeJson(folder,'personal.json',struct('count',9,'step',.2));
            [actual,record]=mdemat.application.experiment.resolveOptions(entry,struct('configFile',file,'count',3));
            test.verifyEqual(actual.count,3);test.verifyEqual(actual.step,.2);
            test.verifyEqual(record.Origins.count,"explicit");test.verifyEqual(record.Origins.step,"file");
            test.verifyEqual(record.Origins.enabled,"default");
            test.verifyEqual(record.ExplicitKeys,["configFile","count"]);
            test.verifyEqual(strlength(record.FileSHA256),64);
        end
        function explicitEmptySuppressesAFileValueWithoutBecomingOmission(test)
            [entry,folder]=fixture(test);
            file=writeJson(folder,'personal.json',struct('times',[.1,.2]));
            [actual,record]=mdemat.application.experiment.resolveOptions(entry,struct('configFile',file,'times',[]));
            test.verifyEmpty(actual.times);test.verifyEqual(record.Origins.times,"explicit");
            inherited=mdemat.application.experiment.resolveOptions(entry,struct('configFile',file));
            test.verifyEqual(inherited.times,[.1,.2]);
        end
        function plainDefaultsChangeWithoutExecutingTheEntrypoint(test)
            [entry,folder]=fixture(test);
            first=mdemat.application.experiment.resolveOptions(entry);
            defaults=jsondecode(fileread(fullfile(folder,'optionFixture.options.json')));
            defaults.count=7;writeJson(folder,'optionFixture.options.json',defaults);
            [next,record]=mdemat.application.experiment.resolveOptions(entry);
            explicit=mdemat.application.experiment.resolveOptions(entry,struct('count',first.count));
            test.verifyEqual(next.count,7);test.verifyEqual(explicit.count,3);
            test.verifyEqual(record.Origins.count,"default");
            test.verifyFalse(isfile(fullfile(folder,'entry-was-executed')));
        end
        function cellsVectorsAndPermittedInfinityKeepTheirMathematicalMeaning(test)
            [entry,folder]=fixture(test);
            file=writeJson(folder,'personal.json',struct('pair',[-8,8], ...
                'penalty',{{'all','right';'left',''}},'limit',"Inf"));
            actual=mdemat.application.experiment.resolveOptions(entry,struct('configFile',file));
            test.verifyEqual(actual.pair,[-8,8]);test.verifySize(actual.pair,[1,2]);
            test.verifyEqual(string(actual.penalty),["all","right";"left",""]);
            test.verifyEqual(actual.limit,Inf);
        end
        function fileErrorsCannotBypassNativeDataConstraints(test)
            [entry,folder]=fixture(test);
            bad={struct('unknown',1),struct('count',1.5),struct('step',-1), ...
                struct('pair',[1,2,3]),struct('enabled',1),struct('configFile',"another.json")};
            ids=["mdemat:experiment:UnknownParameter",repmat("mdemat:experiment:InvalidParameter",1,4), ...
                "mdemat:experiment:ConfigurationChain"];
            for index=1:numel(bad)
                file=writeJson(folder,"bad-"+index+".json",bad{index});
                test.verifyError(@()mdemat.application.experiment.resolveOptions(entry,struct('configFile',file)),ids(index));
            end
            file=writeJson(folder,'code.json',struct('count',"system('must_not_run')"));
            test.verifyError(@()mdemat.application.experiment.resolveOptions(entry,struct('configFile',file)), ...
                'mdemat:experiment:InvalidParameter');
            test.verifyFalse(isfile(fullfile(folder,'entry-was-executed')));
        end
        function personalPathDirectivesAreRejectedWithoutChangingEnvironment(test)
            [entry,folder]=fixture(test);file=fullfile(folder,'paths.txt');
            fid=fopen(file,'w');fprintf(fid,'OPTION=count=4\nMATLABPATH=%s\n',folder);fclose(fid);
            beforePath=path;beforeDirectory=pwd;
            test.verifyError(@()mdemat.application.experiment.resolveOptions(entry,struct('configFile',file)), ...
                'mdemat:experiment:ConfigurationPaths');
            test.verifyEqual(path,beforePath);test.verifyEqual(pwd,beforeDirectory);
            file=writeJson(folder,'paths.json',struct('outputDirectory','results'));
            actual=mdemat.application.experiment.resolveOptions(entry,struct('configFile',file));
            test.verifyEqual(actual.outputDirectory,string(fullfile(folder,'results')));
        end
        function ambiguousJsonKeysCannotChangeTheMathematicalInput(test)
            [entry,folder]=fixture(test);file=fullfile(folder,'ambiguous.json');
            texts={'{"count":4,"count":5}', ...
                '{"count":4,"\u0063ount":5}','{"not-a-parameter":4}'};
            identifiers=["mdemat:experiment:DuplicateOption","mdemat:experiment:DuplicateOption", ...
                "mdemat:experiment:ConfigurationKey"];
            for index=1:numel(texts)
                stream=fopen(file,'w');fwrite(stream,texts{index},'char');fclose(stream);
                test.verifyError(@()mdemat.application.experiment.resolveOptions(entry, ...
                    struct('configFile',string(file))),identifiers(index));
            end
            stream=fopen(file,'w');fprintf(stream,'%s', ...
                ['{"times":',repmat('[',1,65),'0',repmat(']',1,65),'}']);fclose(stream);
            test.verifyError(@()mdemat.application.experiment.resolveOptions(entry, ...
                struct('configFile',string(file))),'mdemat:experiment:ConfigurationJSON');
            test.verifyFalse(isfile(fullfile(folder,'entry-was-executed')));
        end
        function nativeComplexDataRetainsTheDeclaredMathematicalDomain(test)
            [entry,folder]=fixture(test);
            actual=mdemat.application.experiment.resolveOptions(entry,struct('coefficient',1+2i));
            test.verifyEqual(actual.coefficient,1+2i);
            test.verifyError(@()mdemat.application.experiment.writeOptions(fullfile(folder,'complex.json'), ...
                struct('coefficient',1+2i)),'mdemat:experiment:ConfigurationData');
        end
        function finiteCaseSelectionsComeFromTheirActualNativeContracts(test)
            implicit=["Bdf2","Bdf3","Imp","Sdirk2","Sdirk3","Sdirk4","Esdirk3"];
            explicit=["Fe","Emp","Heun","Ssprk2","Ssprk3","Exrk4"];
            imex=["Ars111","Ars222","Ars443"];
            vanDerPol=["Be","Bdf2","Bdf3","Sdirk2","Sdirk3", ...
                "Fe","Heun","Exrk4","Ssprk3",imex];
            cases={"ellipticStudy","boundary",["periodic","dirichlet","neumann","robin","mixed"]; ...
                "diffusionStudy","boundary",["periodic","dirichlet","neumann","robin","mixed"]; ...
                "manufacturedBurgersStudy","boundary",["periodic","exterior"]; ...
                "protheroRobinsonExample","methods",[implicit,explicit,imex, ...
                    "LT-ImplEx","Strang-ImplEx","LT-ExplExpl","Strang-ExplExpl"]; ...
                "protheroRobinsonConvergenceStudy","methods", ...
                    ["Be",implicit,explicit,imex,"LieTrotter","Strang"]; ...
                "vanDerPolExample","methods",vanDerPol; ...
                "heatEquationExample","methods",vanDerPol(vanDerPol~="Sdirk3")};
            for index=1:size(cases,1)
                entry=cases{index,1};name=cases{index,2};choices=cases{index,3};
                definition=mdemat.application.experiment.exampleDefinition(entry);
                source=mdemat.application.experiment.inspectExampleSource(definition.AbsolutePath);
                test.assertTrue(source.Valid,join(source.Diagnostics,newline));
                native=source.Parameters(string({source.Parameters.Name})==name);
                schema=definition.Parameters(string({definition.Parameters.Name})==name);
                test.verifyEqual(native.Choices,choices,char(entry));
                test.verifyEqual(schema.Choices,choices,char(entry));
                values=struct();values.(name)=choices([1,end]);
                if name=="boundary",values.(name)=choices(1);end
                resolved=mdemat.application.experiment.resolveOptions(definition.AbsolutePath,values);
                test.verifyEqual(resolved.(name),values.(name));
                if name=="methods"
                    values.methods=[];
                    resolved=mdemat.application.experiment.resolveOptions(definition.AbsolutePath,values);
                    test.verifyEmpty(resolved.methods,'An explicit [] continues to select all case methods.');
                end
                values.(name)="definitelyUnknownValue";
                test.verifyError(@()mdemat.application.experiment.resolveOptions(definition.AbsolutePath,values), ...
                    'mdemat:experiment:InvalidParameter');
            end
        end
        function resultContractDoesNotInterpretScientificPayload(test)
            tableValue=table(1,2,'VariableNames',{'H','L2'});
            result=mdemat.common.execution.exampleResult("test","accuracy","notApplicable", ...
                tables=struct('Accuracy',tableValue),solution={1,2},details=struct('Meaning',"explicit"));
            test.verifyTrue(isscalar(result));test.verifyEqual(result.Solution,{1,2});
            test.verifyEqual(string(fieldnames(result)),["Version";"Problem";"Experiment";"MeshType"; ...
                "State";"Solution";"Tables";"Report";"Manifest";"Visualization";"Details"]);
            test.verifyEqual(result.Version,'1.0.0');test.verifyEmpty(fieldnames(result.Report));
            test.verifyError(@()mdemat.common.execution.exampleResult("x","y","notApplicable", ...
                tables=struct('Accuracy',1)),'mdemat:execution:ExampleTables');
        end
    end
end
function [entry,folder]=fixture(test)
owned=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);folder=owned.Folder;
entry=fullfile(folder,'optionFixture.m');
lines=["function options=optionFixture(options)";"arguments"; ...
    "options.count (1,1) double {mustBeInteger,mustBePositive,mustBeFinite}"; ...
    "options.step (1,1) double {mustBePositive,mustBeFinite}"; ...
    "options.coefficient double {mustBeFinite}";"options.enabled (1,1) logical";"options.times (1,:) double {mustBeFinite}"; ...
    "options.pair (1,2) double {mustBeFinite}";"options.penalty (2,2) cell"; ...
    "options.limit (1,1) double {mustBePositive}";"options.outputDirectory (1,1) string"; ...
    "options.configFile (1,1) string";"end"; ...
    "error('mdemat:test:NotExecuted','Reading defaults must not execute mathematics.');";"end"];
fid=fopen(entry,'w');fprintf(fid,'%s\n',lines);fclose(fid);
defaults=struct('count',3,'step',.1,'coefficient',1,'enabled',false,'times',[], ...
    'pair',[-1,1],'penalty',{{'','right';'left',''}},'limit',"Inf", ...
    'outputDirectory',"",'configFile',"");
writeJson(folder,'optionFixture.options.json',defaults);
end
function file=writeJson(folder,name,value)
file=string(fullfile(folder,name));fid=fopen(file,'w','n','UTF-8');guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',mdemat.application.experiment.formatOptionsJSON(value));
end
