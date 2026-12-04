function plan = buildfile
%BUILDFILE Analyze, test, assess, package and verify with MATLAB buildtool.
plan = buildplan(localfunctions);
plan.DefaultTasks = ["analyzer", "test"];
plan("numerical").Dependencies = ["femFamilies", "femConvergence"];
plan("package").Dependencies = ["analyzer", "test", "numerical"];
plan("nativeTest").Dependencies = "native";
end

function analyzerTask(~)
% Check every distributable MATLAB file and save all analyzer findings.
utility("analyzeSource");
end

function checkTask(~)
% Compatibility spelling for the analyzer task.
utility("analyzeSource");
end

function testTask(~)
% Run the required numerical contracts and enforce measured coverage.
utility("runToolboxTests", Coverage=true);
end

function numericalTask(~)
% Run independently selected numerical and solver tests.
utility("runToolboxTests", Suite="numerical");
end

function femFamiliesTask(~)
% Require all 76 family/cell/order cases, including native DG variants.
root=fileparts(mfilename('fullpath'));original=path;
guard=onCleanup(@()path(original));setupMdeMat;
output=fullfile(root,'outputs','checks');if ~isfolder(output),mkdir(output);end
report=utility("verifyFemFamilies",outputFile=fullfile(output,'fem-family-matrix.json'),failOnFailure=true);
assert(report.Passed&&report.RequiredCases==76&&report.CompletedCases==76, ...
    'mdemat:build:FemFamilyGate','The complete 76-case family matrix is required.');
end

function femConvergenceTask(~)
% Require the full representative refinement catalog without case filters.
root=fileparts(mfilename('fullpath'));original=path;
guard=onCleanup(@()path(original));setupMdeMat;
output=fullfile(root,'outputs','checks');if ~isfolder(output),mkdir(output);end
report=utility("verifyFemConvergence",outputFile=fullfile(output,'fem-convergence.json'), ...
    caseIds=strings(1,0),failOnFailure=true);
assert(report.FullCatalogPassed&&report.CatalogCases==29&&report.SelectedCases==29, ...
    'mdemat:build:FemConvergenceGate','The complete representative FEM convergence catalog is required.');
end

function symbolicTask(~)
% Require the optional symbolic capability explicitly.
utility("runToolboxTests", Suite="symbolic");
end

function lowrankTask(~)
% Require the optional native HT and TT capabilities explicitly.
utility("runToolboxTests", Suite="lowrank");
end

function packageTask(~)
% Stage reviewed payload and create an installable .mltbx.
utility("packageToolboxArtifact");
end

function nativeTask(~)
% Explicit optional host build; ordinary MATLAB tests require no compiler.
utility("buildNativeKernels");
end

function nativeTestTask(~)
% Compiled conformance is explicit and never hidden as a skipped unit test.
utility("runNativeTests");
end

function verifyPackageTask(~)
% Verify an existing artifact in a fresh external MATLAB process.
root = fileparts(mfilename('fullpath'));
metadata = jsondecode(fileread(fullfile(root, 'toolbox', 'resources', 'toolbox.json')));
utility("verifyPackageArtifact", fullfile(root, 'release', ...
    "MdeMat-" + metadata.version + ".mltbx"));
end

function varargout=utility(name, varargin)
root = fileparts(mfilename('fullpath'));
original = path;
guard = onCleanup(@() path(original));
addpath(fullfile(root, 'buildUtilities'));
if nargout,[varargout{1:nargout}]=feval(name,varargin{:});else,feval(name,varargin{:});end
end
