function [results,report] = runTests(options)
%RUNTESTS Run explicit suites with scoped source setup and complete diagnostics.
%   runTests() runs required unit/regression/migrated/numerical tests.
%   Suite="all" additionally requires Symbolic and native HT/TT capabilities;
%   both this frontend and buildtool use the identical suite definitions.
%   Pattern and discovered/selected/executed identities are saved in REPORT.
%   FailOnFailure=false returns completed results even if evidence writing
%   fails; the second output preserves evidenceErrors and the primary outcome.
arguments
    options.Suite (1,1) string = "required"
    options.OutputFile (1,1) string = ""
    options.Pattern (1,1) string = ""
    options.FailOnFailure (1,1) logical = true
end
root=fileparts(mfilename('fullpath'));
old=path;guard=onCleanup(@()path(old));
addpath(fullfile(root,'buildUtilities'));
args=namedargs2cell(options);
[results,report]=executeToolboxTests(root,args{:});
end
