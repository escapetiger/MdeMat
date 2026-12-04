function [results,report] = executeToolboxTests(root,options)
%EXECUTETOOLBOXTESTS Shared discovery/run/evidence contract for both frontends.
%   Evidence is produced after results exist. XML/coverage plugins write only
%   to an owned native temporary directory; requested destinations cannot
%   erase the primary TestResult or replace a numerical failure.
arguments
    root (1,1) string
    options.Suite (1,1) string {mustBeMember(options.Suite,["required","numerical","symbolic","lowrank","all"])} = "required"
    options.Pattern (1,1) string = ""
    options.OutputFile (1,1) string = ""
    options.JUnitFile (1,1) string = ""
    options.Coverage (1,1) logical = false
    options.CoverageFile (1,1) string = ""
    options.MinimumCoverage (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative,mustBeLessThanOrEqual(options.MinimumCoverage,1)} = 0.8
    options.FailOnFailure (1,1) logical = true
end
originalPath=path;pathGuard=onCleanup(@()path(originalPath));
originalRng=rng;rngGuard=onCleanup(@()rng(originalRng));
visible=get(groot,'DefaultFigureVisible');graphicsGuard=onCleanup(@()set(groot,'DefaultFigureVisible',visible));
set(groot,'DefaultFigureVisible','off');
results=[];primary=[];
report=struct('schemaVersion',2,'mode',char(options.Suite),'suite',char(options.Suite), ...
    'release',version('-release'),'matlabVersion',version,'computer',computer, ...
    'capturedUTC',char(datetime('now',TimeZone='UTC')),'root',char(root), ...
    'workingDirectory',pwd,'pattern',char(options.Pattern),'status','NOT_STARTED', ...
    'discovered',{{}},'selected',{{}},'executed',{{}},'sourceIdentity',struct(), ...
    'passed',0,'failed',0,'incomplete',0,'results',struct([]), ...
    'coverageMeasured',options.Coverage,'statementCoverage',NaN, ...
    'minimumCoverage',options.MinimumCoverage,'coverageExclusions',{{}}, ...
    'evidenceErrors',struct('Phase',{},'Identifier',{},'Message',{}));
work=tempname;mkdir(work);workGuard=onCleanup(@()removeWork(work));
try
    % Observe the caller before setup/version discovery loads our own code.
    report.loadedMdeMatSources=checkLoadedSources(root);
    report.sessionWasWarm=~isempty(report.loadedMdeMatSources);
    addpath(root,'-begin');setupMdeMat();
    % Development-only method demonstrations validate the library without
    % becoming installed application examples or default toolbox paths.
    fixtureRoot=fullfile(root,'tests','helpers','methodDemos');
    if isfolder(fixtureRoot),addpath(genpath(fixtureRoot));end
    identity=mdemat.utils.environment.versionInfo();
    report.toolboxVersion=identity.ToolboxVersion;
    report.sourceIdentity=sourceIdentity(root);
    folders=["unit","regression","numerical"];
    if options.Suite=="numerical",folders=["numerical","regression/solvers"];
    elseif options.Suite=="symbolic",folders="optional/symbolic";
    elseif options.Suite=="lowrank",folders="optional/lowrank";
    elseif options.Suite=="all",folders=[folders,"optional/symbolic","optional/lowrank"];
    end
    if any(folders=="optional/symbolic") && (~license('test','Symbolic_Toolbox') || exist('sym','file')~=2)
        error('mdemat:test:SymbolicRequired','This explicit suite requires Symbolic Math Toolbox.');
    end
    suite=[];
    for folder=folders
        location=fullfile(root,'tests',folder);
        if ~isfolder(location),error('mdemat:test:MissingSuite','Missing declared test folder: %s.',location);end
        part=matlab.unittest.TestSuite.fromFolder(location,IncludingSubfolders=true,InvalidFileFoundAction="error");
        if isempty(suite),suite=reshape(part,1,[]);else,suite=[suite,reshape(part,1,[])];end %#ok<AGROW>
    end
    report.discovered=cellstr(string({suite.Name}));
    if strlength(options.Pattern)>0
        matches=~cellfun(@isempty,regexp({suite.Name},char(options.Pattern),'once'));
        suite=suite(matches);
    end
    if isempty(suite),error('mdemat:test:EmptySuite','No tests selected for suite %s and pattern %s.',options.Suite,options.Pattern);end
    report.selected=cellstr(string({suite.Name}));
    runner=matlab.unittest.TestRunner.withTextOutput;
    runner.addPlugin(matlab.unittest.plugins.DiagnosticsRecordingPlugin);
    junit=fullfile(work,'results.xml');coverage=fullfile(work,'coverage.xml');
    if strlength(options.JUnitFile)>0
        runner.addPlugin(matlab.unittest.plugins.XMLPlugin.producingJUnitFormat(junit));
    end
    if options.Coverage
        files=dir(fullfile(root,'toolbox','+mdemat','**','*.m'));
        paths=string(fullfile({files.folder},{files.name}));
        excluded=contains(paths,fullfile('+integrate','private')) | contains(paths,[filesep,'+symbolic',filesep]);
        report.coverageExclusions=cellstr(paths(excluded));
        format=matlab.unittest.plugins.codecoverage.CoberturaFormat(coverage);
        runner.addPlugin(matlab.unittest.plugins.CodeCoveragePlugin.forFile(paths(~excluded), ...
            MetricLevel='statement',Producing=format));
    end
    results=runner.run(suite);
    report.executed=cellstr(string({results.Name}));
    report.results=resultRecords(results);
    report.passed=sum([results.Passed]);report.failed=sum([results.Failed]);report.incomplete=sum([results.Incomplete]);
    report.tests=string({results.Name});
    report.status='PASSED';
    if report.failed>0 || report.incomplete>0
        report.status='FAILED';
        primary=testFailure(results,options.Suite,report.failed,report.incomplete);
    end
    if options.Coverage
        try
            document=xmlread(coverage);
            report.statementCoverage=str2double(char(document.getDocumentElement().getAttribute('line-rate')));
            if ~isfinite(report.statementCoverage) || report.statementCoverage<options.MinimumCoverage
                error('mdemat:test:CoverageBelowTarget','Measured statement coverage is below the declared %.2f%% gate.',100*options.MinimumCoverage);
            end
        catch failure
            recordEvidence('Coverage',failure);
        end
    end
    copyEvidence(junit,options.JUnitFile,'JUnit');
    copyEvidence(coverage,options.CoverageFile,'CoverageFile');
catch failure
    primary=failure;
    report.status='SETUP_OR_RUN_FAILED';
    report.primaryError=struct('Identifier',failure.identifier,'Message',failure.message, ...
        'Stack',getReport(failure,'extended','hyperlinks','off'));
end
if ~isempty(report.evidenceErrors),report.status='FAILED';end
if ~isempty(primary) && ~isfield(report,'primaryError')
    report.primaryError=struct('Identifier',primary.identifier,'Message',primary.message, ...
        'Stack',getReport(primary,'extended','hyperlinks','off'));
end
if strlength(options.OutputFile)>0
    try
        writeJson(options.OutputFile,report);
    catch failure
        recordEvidence('JSON',failure);
    end
end
if ~isempty(report.evidenceErrors)
    report.status='FAILED';
    for k=1:numel(report.evidenceErrors)
        entry=report.evidenceErrors(k);
        evidenceFailure=MException('mdemat:test:EvidenceWrite','%s: %s',entry.Phase,entry.Message);
        if isempty(primary),primary=evidenceFailure;else,primary=addCause(primary,evidenceFailure);end
    end
end
if options.FailOnFailure && ~isempty(primary),throwAsCaller(primary);end
if ~options.FailOnFailure && ~isempty(report.evidenceErrors)
    warning('mdemat:test:EvidenceWrite','Tests returned; evidence errors are preserved in the second report output.');
end

    function recordEvidence(phase,failure)
        report.evidenceErrors(end+1)=struct('Phase',phase,'Identifier',failure.identifier,'Message',failure.message);
    end
    function copyEvidence(source,target,phase)
        if strlength(target)==0,return;end
        try
            if ~isfile(source)
                error('mdemat:test:MissingEvidence','The native %s evidence file was not produced.',phase);
            end
            parent=fileparts(target);if strlength(parent)>0 && ~isfolder(parent),mkdir(parent);end
            [ok,message]=copyfile(source,target);if ~ok,error('mdemat:test:EvidenceWrite','%s',message);end
        catch failure
            recordEvidence(phase,failure);
        end
    end
end

function failure=testFailure(results,suite,failed,incomplete)
% Keep the first native exception/qualification and its original diagnostic stack.
summary=MException('mdemat:test:Failed','Suite %s: %d failed, %d incomplete tests.', ...
    suite,failed,incomplete);
failure=summary;
first=find([results.Failed] | [results.Incomplete],1);
records=results(first).Details.DiagnosticRecord.selectFailed();
if isempty(records),records=results(first).Details.DiagnosticRecord.selectIncomplete();end
if isempty(records),return;end
record=records(1);
if isprop(record,'Exception') && isa(record.Exception,'MException')
    failure=addCause(record.Exception,summary);
else
    qualification=MException('mdemat:test:QualificationFailed','%s:\n%s', ...
        results(first).Name,char(record.Report));
    failure=addCause(summary,qualification);
end
end

function records=resultRecords(results)
records=struct('name',{},'passed',{},'failed',{},'incomplete',{},'duration',{},'diagnostics',{});
for k=1:numel(results)
    details='';
    if results(k).Failed || results(k).Incomplete
        diagnostics=results(k).Details.DiagnosticRecord;
        for j=1:numel(diagnostics),details=[details,char(diagnostics(j).Report),newline];end %#ok<AGROW>
    end
    records(end+1)=struct('name',char(results(k).Name),'passed',results(k).Passed, ...
        'failed',results(k).Failed,'incomplete',results(k).Incomplete, ...
        'duration',results(k).Duration,'diagnostics',details); %#ok<AGROW>
end
end
function identity=sourceIdentity(root)
files=[dir(fullfile(root,'toolbox','**','*')); ...
    dir(fullfile(root,'tests','**','*.m'));dir(fullfile(root,'*.m')); ...
    dir(fullfile(root,'tests','fixtures','**','*')); ...
    dir(fullfile(root,'buildUtilities','**','*.m')); ...
    dir(fullfile(root,'third_party','ganapol','*.m')); ...
    dir(fullfile(root,'third_party','ganapol','private','*.m'))];
files=files(~[files.isdir]);
records=repmat(struct('Path','','SHA256',''),numel(files),1);
for k=1:numel(files)
    file=fullfile(files(k).folder,files(k).name);fid=fopen(file,'rb');
    if fid<0,error('mdemat:test:SourceRead','Cannot read source identity: %s.',file);end
    guard=onCleanup(@()fclose(fid));bytes=fread(fid,Inf,'*uint8');clear guard
    hash=digest(bytes);
    relative=file(strlength(root)+2:end);
    records(k)=struct('Path',strrep(relative,'\','/'),'SHA256',hash);
end
[~,order]=sort(string({records.Path}));records=records(order);
identity=struct('Version',1,'Algorithm','SHA-256','Files',records, ...
    'Scope','All toolbox payload files, test MATLAB/fixture files, root/build MATLAB source and first-party Ganapol adapters; whole-repository closure is independently audited.', ...
    'Fingerprint',digest(unicode2native(jsonencode(records),'UTF-8')));
end
function hash=digest(bytes)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(typecast(uint8(bytes(:)),'int8'));
hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
function matching=checkLoadedSources(root)
loaded=inmem('-completenames');matching={};expected=strrep(char(fullfile(root,'toolbox')),'\','/');
for k=1:numel(loaded)
    file=strrep(loaded{k},'\','/');
    if contains(file,'/+mdemat/'),matching{end+1}=file;end %#ok<AGROW>
    if contains(file,'/+mdemat/') && (~startsWith(file,[expected,'/'],IgnoreCase=ispc) || ~isfile(file))
        error('mdemat:test:SourceConflict','Loaded MdeMat code belongs to another source tree: %s. Use a fresh MATLAB process.',file);
    end
end
end
function writeJson(file,report)
parent=fileparts(file);if strlength(parent)>0 && ~isfolder(parent),mkdir(parent);end
fid=fopen(file,'w','n','UTF-8');if fid<0,error('mdemat:test:EvidenceWrite','Cannot write %s.',file);end
guard=onCleanup(@()fclose(fid));
fprintf(fid,'%s\n',jsonencode(report,PrettyPrint=true));
end
function removeWork(folder)
if isfolder(folder),try,rmdir(folder,'s');catch,end,end
end
