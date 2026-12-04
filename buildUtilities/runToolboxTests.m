function report = runToolboxTests(options)
%RUNTOOLBOXTESTS Build frontend of the same explicit runTests suite contract.
%   Required is the base-MATLAB gate. All explicitly includes optional symbolic
%   and native low-rank suites. Coverage measures production statements only.
arguments
    options.Suite (1,1) string = "required"
    options.Coverage (1,1) logical = false
    options.MinimumCoverage (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative,mustBeLessThanOrEqual(options.MinimumCoverage,1)} = 0.8
end
root=fileparts(fileparts(mfilename('fullpath')));
output=fullfile(root,'outputs','checks');
[~,report]=executeToolboxTests(root,Suite=options.Suite,Coverage=options.Coverage, ...
    MinimumCoverage=options.MinimumCoverage,OutputFile=fullfile(output,options.Suite+'-tests.json'), ...
    JUnitFile=fullfile(output,options.Suite+'-tests.xml'), ...
    CoverageFile=fullfile(output,options.Suite+'-coverage.xml'));
end
