function report = runNativeTests()
%RUNNATIVETESTS Explicit compiled-kernel gate; missing MEX is a failure.
root=fileparts(fileparts(mfilename('fullpath')));
original=path;guard=onCleanup(@()path(original));
addpath(root);setupMdeMat;
suite=matlab.unittest.TestSuite.fromFolder(fullfile(root,'tests','native'),IncludingSubfolders=true);
assert(~isempty(suite),'mdemat:test:EmptySuite','The native kernel suite is empty.');
runner=matlab.unittest.TestRunner.withTextOutput;
runner.addPlugin(matlab.unittest.plugins.DiagnosticsRecordingPlugin);
results=runner.run(suite);
report=struct('Schema','MdeMat.nativeTests','Version','1.0.0','Release',version('-release'), ...
    'Passed',sum([results.Passed]),'Failed',sum([results.Failed]), ...
    'Incomplete',sum([results.Incomplete]),'Tests',string({results.Name}), ...
    'AllPassed',all([results.Passed]),'Diagnostics',{{}});
for k=find([results.Failed]|[results.Incomplete])
    records=results(k).Details.DiagnosticRecord;
    for j=1:numel(records),report.Diagnostics{end+1}=char(records(j).Report);end %#ok<AGROW>
end
writeBuildEvidence(fullfile(root,'outputs','checks','native-tests.json'),report);
assert(report.AllPassed&&report.Incomplete==0,'mdemat:test:NativeFailed','Native kernel validation failed; inspect the complete report.');
end
