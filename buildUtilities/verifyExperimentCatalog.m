function report=verifyExperimentCatalog(options)
%VERIFYEXPERIMENTCATALOG Execute the whole declared GUI catalog natively.
%   All numerical entries execute ordinary named-parameter calls using the
%   explicit test data in tests/helpers/exampleTestOptions.m. Every declared
%   research sample is separately validated. No production execution mode or
%   hidden numerical preset is introduced. All entries run even after failure.
%   Third-party reference drivers are not application entries.
%   Unavailable entries are UNAVAILABLE, never PASS. The postprocessor receives two real verified table exports;
%   its output identity, row ordering and exact values are checked separately.
%   Evidence is updated after every entry so partial progress survives an
%   interrupted native session. Existing evidence receives a new filename.
arguments
    options.outputFile (1,1) string = ""
end
root=fileparts(fileparts(mfilename('fullpath')));
callerPath=path;callerFolder=pwd;
environment=onCleanup(@()restoreEnvironment(callerPath,callerFolder));
addpath(fullfile(root,'toolbox'));
fixtureFile=fullfile(root,'tests','helpers','exampleTestOptions.m');
assert(isfile(fixtureFile),'mdemat:build:ExperimentFixtures','The explicit test parameter data is missing.');
addpath(fileparts(fixtureFile));
if strlength(options.outputFile)==0
    name="experiment-catalog.json";
    options.outputFile=fullfile(root,'outputs','checks',name);
end
outputFile=unusedEvidencePath(options.outputFile);
catalog=mdemat.application.experiment.exampleCatalog();
assert(numel(catalog)==31&&~any([catalog.SourceOnly])&& ...
    isequal(sort(unique([catalog.Family])),sort(["ode","elliptic","hyperbolic","parabolic","radiation","plasma"])), ...
    'mdemat:build:ExperimentScope','The application catalog must contain exactly the six retained problem families.');
required=["Version","Problem","Experiment","MeshType","State","Solution", ...
    "Tables","Report","Manifest","Visualization","Details"];
blank=struct('Id',"",'Family',"",'Role',"",'Available',false,'SourceOnly',false, ...
    'State',"NOT_RUN",'Seconds',0,'ParametersValidated',false,'ResultContract',false, ...
    'SampleParametersValidated',false,'SampleValidationSource',"", ...
    'Identity',struct(),'Tables',struct(),'Failure',struct(),'ObservationErrors',strings(0,1), ...
    'ArtifactChecks',struct(),'SourceSHA256',"",'DefaultSHA256',"",'Parameters',struct());
entries=repmat(blank,numel(catalog),1);
report=struct('Version','1.0.0','Mode',"explicit-fixtures",'Status','RUNNING','MATLAB',version('-release'), ...
    'GeneratedAtUTC',timestamp(),'EvidenceFile',outputFile,'Scope', ...
    'All retained application entries with explicit numerical test inputs, plus verified plasma table merging; no scientific claim beyond original assertions.', ...
    'TestParameterFixtureSHA256',fileDigest(fixtureFile), ...
    'CatalogSHA256',fileDigest(fullfile(root,'toolbox','resources','experiments.json')), ...
    'ExpectedResultFields',required,'Entries',entries,'Summary',struct());
for index=1:numel(catalog)
    definition=catalog(index);entry=blank;
    entry.Id=definition.Id;entry.Family=definition.Family;entry.Role=definition.Role;
    entry.Available=definition.Available;entry.SourceOnly=definition.SourceOnly;
    clock=tic;owner=[];temporary=[];
    fprintf('[%d/%d] %s\n',index,numel(catalog),definition.Id);
    try
        if ~definition.Available
            entry.State="UNAVAILABLE";
            entry.Failure=struct('Identifier','mdemat:experiment:Unavailable', ...
                'Message',definition.UnavailableReason,'Stack',struct([]),'Report',definition.UnavailableReason);
        else
            entry.SourceSHA256=fileDigest(definition.AbsolutePath);
            entry.DefaultSHA256=definition.Source.DefaultSHA256;
            if definition.Role=="postprocess"
                [parameters,temporary]=postprocessFixture();
                mdemat.application.experiment.validateRequest(definition.Id,parameters);
                entry.SampleParametersValidated=true;
                entry.SampleValidationSource="Owned real verified-table fixture replaces the documented user-directory placeholders.";
            else
                sample=mdemat.application.experiment.validateRequest(definition.Id,definition.SampleParameters);
                entry.SampleParametersValidated=true;entry.SampleValidationSource="Declared normal SampleParameters";
                parameters=exampleTestOptions(definition.Id);
            end
            request=mdemat.application.experiment.validateRequest(definition.Id,parameters);
            entry.ParametersValidated=true;entry.Parameters=request.Parameters;
            owner=mdemat.application.experiment.ExperimentRun(request);
            result=owner.run(throwOnFailure=false);
            entry.State=owner.State;entry.Seconds=owner.ElapsedSeconds;
            entry.ObservationErrors=owner.ObservationErrors;
            if owner.State=="COMPLETED"
                assert(isstruct(result)&&isscalar(result)&& ...
                    isequal(string(fieldnames(result)).',required), ...
                    'mdemat:build:ExperimentResult','Result must retain exactly the eleven declared fields.');
                assert(strcmp(result.Version,'1.0.0'), ...
                    'mdemat:build:ExperimentVersion','Example result version must remain 1.0.0.');
                entry.ResultContract=true;
                entry.Identity=resultIdentity(result);
                entry.Tables=tableIdentity(result.Tables);
                if definition.Role=="postprocess"
                    entry.ArtifactChecks=verifyMergedOutput(parameters.outputDir);
                end
                entry.State="PASS";
            else
                entry.Failure=owner.Error;
            end
        end
    catch failure
        entry.State="FAILED";
        entry.Failure=struct('Identifier',failure.identifier,'Message',failure.message, ...
            'Stack',failure.stack,'Report',getReport(failure,'extended','hyperlinks','off'));
    end
    if entry.Seconds==0,entry.Seconds=toc(clock);end
    if ~isempty(owner),delete(owner);end
    clear temporary
    report.Entries(index)=entry;
    report.Summary=summarize(report.Entries);
    report.GeneratedAtUTC=timestamp();
    writeBuildEvidence(outputFile,report);
    fprintf('  %s in %.3g seconds\n',entry.State,entry.Seconds);
end
report.Status="PASS";
if report.Summary.Failed>0,report.Status="FAILED";
elseif report.Summary.Unavailable>0,report.Status="INCOMPLETE";end
report.GeneratedAtUTC=timestamp();
writeBuildEvidence(outputFile,report);
end

function value=resultIdentity(result)
fields=string(fieldnames(result)).';
classes=strings(size(fields));shapes=cell(size(fields));
for k=1:numel(fields)
    item=result.(fields(k));classes(k)=string(class(item));shapes{k}=size(item);
end
value=struct('Version',string(result.Version),'Problem',string(result.Problem), ...
    'Experiment',string(result.Experiment),'MeshType',string(result.MeshType), ...
    'Fields',fields,'Classes',classes,'Sizes',{shapes});
end

function value=tableIdentity(tables)
value=struct();
for key=fieldnames(tables).'
    current=tables.(key{1});
    assert(istable(current),'mdemat:build:ExperimentTable','Every declared result table must be a MATLAB table.');
    value.(key{1})=struct('Rows',height(current),'Columns',width(current), ...
        'VariableNames',string(current.Properties.VariableNames));
end
end

function [parameters,guard]=postprocessFixture()
work=tempname;mkdir(work);
guard=onCleanup(@()removeOwnedFolder(work));
inputDir=fullfile(work,'input');outputDir=fullfile(work,'output');
for k=1:2
    epsilon=1/k;
    values=table([1;2],[.1;.05]*k,'VariableNames',{'Level','L2'});
    values.Properties.UserData=struct('Epsilon',epsilon,'Tau0',10);
    mdemat.utils.io.writeTables(inputDir,struct('Error',values),prefix="source"+k, ...
        metadata=struct('Epsilon',epsilon,'Tau0',10),createDirectory=true);
end
parameters=struct('inputDir',string(inputDir),'outputDir',string(outputDir), ...
    'groupBy',"tau0",'overwrite',false);
end

function checks=verifyMergedOutput(directory)
files=dir(fullfile(directory,'*_manifest.json'));
assert(numel(files)==1,'mdemat:build:ExperimentMerge','Expected one merged verified table export.');
[value,manifest]=mdemat.utils.io.readTables(fullfile(files(1).folder,files(1).name));
assert(istable(value)&&height(value)==4,'mdemat:build:ExperimentMerge','Merged row count or primitive table contract changed.');
assert(isequal(value.epsilon,[1;1;.5;.5])&&isequal(value.tau0,10*ones(4,1))&& ...
    isequal(value.Level,[1;2;1;2])&&isequal(value.L2,[.1;.05;.2;.1]), ...
    'mdemat:build:ExperimentMerge','Merge changed parameters, source row order or exact numerical values.');
assert(strcmp(manifest.Metadata.GroupBy,'tau0'), ...
    'mdemat:build:ExperimentMerge','Merged export lost its declared scientific grouping.');
checks=struct('Passed',true,'VerifiedInputExports',2,'MergedRows',height(value), ...
    'ExactValuesPreserved',true,'SourceRowOrderPreserved',true,'GroupBy','tau0');
end

function result=summarize(entries)
states=[entries.State];
result=struct('Declared',numel(entries),'Passed',nnz(states=="PASS"), ...
    'Failed',nnz(ismember(states,["FAILED","CANCELLED","PARTIAL"])), ...
    'Unavailable',nnz(states=="UNAVAILABLE"),'NotRun',nnz(states=="NOT_RUN"), ...
    'Seconds',sum([entries.Seconds]));
end

function text=timestamp()
text=string(datetime('now',TimeZone='UTC',Format="yyyy-MM-dd'T'HH:mm:ss.SSS'Z'"));
end

function file=unusedEvidencePath(file)
if ~isfile(file),return;end
[folder,name,extension]=fileparts(file);
label=string(datetime('now',Format='yyyyMMdd-HHmmss-SSS'));
file=fullfile(folder,name+"-"+label+extension);
assert(~isfile(file),'mdemat:build:EvidenceExists','Refusing to replace existing evidence %s.',file);
end

function hash=fileDigest(file)
stream=fopen(file,'rb');
if stream<0,error('mdemat:build:SourceRead','Cannot read %s.',file);end
guard=onCleanup(@()fclose(stream));bytes=fread(stream,Inf,'*uint8');
algorithm=java.security.MessageDigest.getInstance('SHA-256');
algorithm.update(typecast(bytes(:),'int8'));
hash=string(lower(reshape(dec2hex(typecast(algorithm.digest(),'uint8'),2).',1,[])));
end

function removeOwnedFolder(folder)
if isfolder(folder),rmdir(folder,'s');end
end

function restoreEnvironment(previousPath,previousFolder)
path(previousPath);
if isfolder(previousFolder),cd(previousFolder);end
end
