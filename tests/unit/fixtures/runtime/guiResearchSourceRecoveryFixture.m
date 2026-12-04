function report=guiResearchSourceRecoveryFixture(root)
%GUIRESEARCHSOURCERECOVERYFIXTURE Edit a fresh process's owned options source.
root=string(java.io.File(char(root)).getCanonicalPath());
temporary=string(java.io.File(tempdir).getCanonicalPath());
current=string(java.io.File(mdemat.utils.environment.toolboxRoot()).getCanonicalPath());
normalized=replace(root,'\','/');prefix=replace(temporary,'\','/');resolved=replace(current,'\','/');
if ispc,normalized=lower(normalized);prefix=lower(prefix);resolved=lower(resolved);end
assert(startsWith(normalized,prefix+"/")&&normalized==resolved, ...
    'mdemat:test:OwnedTemporaryCopy','Edits require the exclusively owned temporary toolbox.');
file=fullfile(root,'examples','elliptic','anisotropicEllipticExample.m');
dataFile=fullfile(root,'examples','elliptic','anisotropicEllipticExample.options.json');
original=readBytes(file);originalData=readBytes(dataFile);
restore=onCleanup(@()restoreFiles(file,original,dataFile,originalData));
report=struct('OnlyOwnedSourceEdited',true,'RemovedOption',struct(),'PendingRepair',struct(),'SourceBytesRestored',false);
try
    report.RemovedOption=removedOption(file,original,dataFile,originalData);
catch failure
    report.RemovedOption=struct('Passed',false,'Error',getReport(failure,'extended','hyperlinks','off'));
end
restoreFiles(file,original,dataFile,originalData);
try
    report.PendingRepair=pendingRepair(file,original,dataFile,originalData);
catch failure
    report.PendingRepair=struct('Passed',false,'Error',getReport(failure,'extended','hyperlinks','off'));
end
clear restore
report.SourceBytesRestored=isequal(readBytes(file),original)&&isequal(readBytes(dataFile),originalData);
end

function result=removedOption(file,original,dataFile,originalData)
restore=onCleanup(@()restoreFiles(file,original,dataFile,originalData)); %#ok<NASGU>
text=native2unicode(reshape(original,1,[]),'UTF-8');
changed=regexprep(text,'(?m)^arguments\s*\r?\n', ...
    char("arguments"+newline+"    options.recoveryScale (1,1) double {mustBeFinite,mustBePositive}"+newline),'once');
assert(~strcmp(changed,text),'mdemat:test:SourceFixture','The owned entry did not accept the test declaration.');
values=jsondecode(native2unicode(reshape(originalData,1,[]),'UTF-8'));values.recoveryScale=7;
writeBytes(file,unicode2native(changed,'UTF-8'));
mdemat.application.experiment.writeOptions(dataFile,values,overwrite=true);
app=mdemat.experiments(visible="off");cleanup=onCleanup(@()release(app)); %#ok<NASGU>
app.selectExample("anisotropicEllipticExample");app.setParameters(struct('resolution',4,'recoveryScale',4));
restoreFiles(file,original,dataFile,originalData);app.refreshSource(force=true);
definition=app.Catalog(string({app.Catalog.Id})==app.SelectedId);
assert(~any(string({definition.Parameters.Name})=="recoveryScale"),'mdemat:test:SourceFixture','The removed option remains declared.');
assert(~isfield(app.Controls,'Research')&&~isfield(app.Controls,'Parameters'), ...
    'mdemat:test:DuplicateEditor','There must be one options editor.');
app.selectSettings("advanced");editor=app.Controls.Editor;row=editor.controls("recoveryScale");
assert(ismember("recoveryScale",editor.VisibleNames)&&strcmp(row.Input.Value,'4'), ...
    'mdemat:test:SourceFixture','The removed explicit edit must remain visible for repair.');
callback=row.Reset.ButtonPushedFcn;callback(row.Reset,[]);
parameters=app.parameters();assert(~isfield(parameters,'recoveryScale'),'mdemat:test:DuplicateEditor','A hidden duplicate restored the removed edit.');
mdemat.application.experiment.validateRequest(app.SelectedId,parameters);
assert(isempty(app.Controller)&&~app.workerStatus().Running,'mdemat:test:SourceFixture','Editing executed mathematics.');
result=struct('Passed',true,'Error',"",'AdvancedHasNoResearch',true, ...
    'OldOverrideRemainedVisible',true,'ResetIsSufficient',true,'NoExampleExecuted',true);
end

function result=pendingRepair(file,original,dataFile,originalData)
restore=onCleanup(@()restoreFiles(file,original,dataFile,originalData)); %#ok<NASGU>
app=mdemat.experiments(visible="off");cleanup=onCleanup(@()release(app)); %#ok<NASGU>
app.selectExample("anisotropicEllipticExample");app.setParameters(struct('resolution',4));
definition=app.Catalog(string({app.Catalog.Id})==app.SelectedId);app.selectSettings("algorithm");
row=app.Controls.Editor.controls("resolution");invalid='{"unfinished":';row.Input.Value=invalid;
callback=row.Input.ValueChangedFcn;callback(row.Input,[]);
values=jsondecode(native2unicode(reshape(originalData,1,[]),'UTF-8'));
nextDefault=definition.SourceDefaults.degree+1;values.degree=nextDefault;values.recoveryScale=7;
text=native2unicode(reshape(original,1,[]),'UTF-8');
changed=regexprep(text,'(?m)^arguments\s*\r?\n', ...
    char("arguments"+newline+"    options.recoveryScale (1,1) double {mustBeFinite,mustBePositive}"+newline),'once');
writeBytes(file,unicode2native(changed,'UTF-8'));
mdemat.application.experiment.writeOptions(dataFile,values,overwrite=true);app.refreshSource(force=true);
row=app.Controls.Editor.controls("resolution");
assert(strcmp(row.Input.Value,invalid),'mdemat:test:SourceFixture','A source update overwrote invalid draft text.');
stamp=app.SourceStatus.Stamp;row.Input.Value='4';callback=row.Input.ValueChangedFcn;callback(row.Input,[]);
app.refreshSource(force=true);parameters=app.parameters();
assert(app.SourceStatus.Stamp==stamp,'mdemat:test:SourceFixture','Repair required another source edit.');
assert(~isfield(parameters,'degree'),'mdemat:test:DefaultReconciliation','An inherited default became an explicit override.');
request=mdemat.application.experiment.validateRequest(app.SelectedId,parameters);
assert(request.EffectiveParameters.degree==nextDefault,'mdemat:test:DefaultReconciliation','The unedited default failed to follow its JSON data.');
assert(parameters.resolution==4,'mdemat:test:SourceFixture','An explicit independent option was lost.');
app.selectSettings("advanced");row=app.Controls.Editor.controls("recoveryScale");
assert(ismember("recoveryScale",app.Controls.Editor.VisibleNames)&&row.Input.Value==7&& ...
        string(row.Source.Text)=="Default"&&~isfield(parameters,'recoveryScale'), ...
    'mdemat:test:SourceFixture','A newly declared default must be visible and remain omitted.');
assert(isempty(app.Controller)&&~app.workerStatus().Running,'mdemat:test:SourceFixture','Editing executed mathematics.');
result=struct('Passed',true,'Error',"",'InvalidTextRetained',true,'NoSecondSourceChange',true, ...
    'NewOptionalRowVisibleAndOmitted',true,'UneditedDefaultFollowedOriginalDefinition',true, ...
    'ExplicitOverrideRetained',true,'NoExampleExecuted',true);
end
function restoreFiles(file,bytes,dataFile,data)
writeBytes(file,bytes);writeBytes(dataFile,data);
end
function bytes=readBytes(file)
stream=fopen(file,'rb');assert(stream>=0);guard=onCleanup(@()fclose(stream)); %#ok<NASGU>
bytes=fread(stream,Inf,'*uint8');
end
function writeBytes(file,bytes)
stream=fopen(file,'wb');assert(stream>=0);guard=onCleanup(@()fclose(stream)); %#ok<NASGU>
assert(fwrite(stream,bytes,'uint8')==numel(bytes));
end
function release(app)
if isvalid(app),delete(app);end
end
