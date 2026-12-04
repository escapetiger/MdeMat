function study = observationStudy(options)
%OBSERVATIONSTUDY Measure bounded observation costs with equivalent solutions.
%   S=observationStudy() runs one warmup and three measured repetitions per
%   mode, silently and without retained files or figures. Repetitions may be
%   three to five. Temporary text/roundtrip files are owned and removed here.
%   OutputDirectory opts into a final primitive report and a sample table
%   export; replacing those files requires Overwrite=true.
%
%   Generic ODE timing includes workspace construction, reset, all accepted
%   steps and checkpoint capture. Its optional callback consumes lower-case
%   primitive events; it creates no execution tracker. Public diffusion timing
%   includes the whole solver call, including assembly and final reports. Its
%   Runtime report covers the accepted ODE segment and excludes spatial
%   assembly. Level=0 is measured with memory disabled and then enabled;
%   sampled Level=0 and Level=1 use identical refresh/memory policies. This
%   separates tracker/callback cost from native sampling on very short runs.
%   The text destination is a borrowed temporary stream: solver
%   calls never own or close it. Console rendering and graphics are not timed.
%
%   Oracles compare exact coefficients, final times and accepted step sizes
%   outside timing. Process memory uses the actual runtime MemoryInterval;
%   forced initial/final samples can occur inside that interval. Returned
%   SampledMaxBytes/SampleCount are process snapshots, never an actual peak
%   or task-exclusive allocation. SnapshotCount counts delivered callbacks,
%   not memory samples or accepted steps. No full-state history is retained.
%   Absolute durations and paired differences describe this warmed bounded
%   workload only; there is no speed/overhead acceptance threshold or claim.
arguments
    options.Repetitions (1, 1) double {mustBeInteger, mustBeFinite, ...
        mustBeGreaterThanOrEqual(options.Repetitions, 3), ...
        mustBeLessThanOrEqual(options.Repetitions, 5)} = 3
    options.Steps (1, 1) double {mustBeInteger, mustBeFinite, ...
        mustBeGreaterThanOrEqual(options.Steps, 2), ...
        mustBeLessThanOrEqual(options.Steps, 100)} = 24
    options.OutputDirectory (1, 1) string = ""
    options.Overwrite (1, 1) logical = false
end
folder = tempname;
[created, message] = mkdir(folder);
if ~created, error('mdemat:benchmark:observationStudy:Directory', '%s', message); end
folderGuard = onCleanup(@() removeFolder(folder));
logFile = fullfile(folder, 'runtime.txt');
stream = fopen(logFile, 'wt');
if stream < 0, error('mdemat:benchmark:observationStudy:Stream', 'Cannot open owned output stream.'); end
streamGuard = onCleanup(@() closeStream(stream));
repetitions = options.Repetitions;
dt = 0.001;
finalTime = options.Steps*dt;

%% Generic coefficient evolution: observer off versus a plain event callback.
genericModes = {'off', 'value-callback'};
genericSeconds = zeros(repetitions, numel(genericModes));
genericCounts = zeros(size(genericSeconds));
genericSteps = zeros(size(genericSeconds));
genericDifference = zeros(size(genericSeconds));
genericLastEvents = cell(size(genericSeconds));
[reference, referenceReport] = runLinear(false, dt, finalTime);
runLinear(true, dt, finalTime); % Warm the callback path separately.
for repetition = 1:repetitions
    for mode = 1:numel(genericModes)
        clock = tic;
        [value, report, count, lastEvent] = runLinear(mode == 2, dt, finalTime);
        genericSeconds(repetition, mode) = toc(clock);
        assert(isequaln(value, reference) && sameEvolution(report, referenceReport), ...
            'mdemat:benchmark:observationStudy:EvolutionChanged', ...
            'The generic observation mode changed accepted numerical results.');
        assert(count == (mode == 2)*(report.Steps+1), ...
            'mdemat:benchmark:observationStudy:CallbackCount', 'Generic accepted-event delivery changed.');
        genericCounts(repetition, mode) = count;
        genericSteps(repetition, mode) = report.Steps;
        genericDifference(repetition, mode) = max(abs(value(:)-reference(:)));
        genericLastEvents{repetition, mode} = lastEvent;
    end
end

%% Public diffusion: no tracker, quiet value snapshots, then borrowed text I/O.
space = mdemat.common.fem.Space( ...
    mdemat.data.mesh.Grid.uniform([0, 1], 4), ...
    mdemat.common.fem.orthotopeExpansion(1, 2, representation="nodal"));
problem = mdemat.application.parabolic.diffusionProblem(1, ...
    @(x) 1+0.1*sin(2*pi*x(1, :)));
publicModes = {'off', 'level-0-no-memory', ...
    'level-0-sampled-memory', 'level-1-sampled-borrowed-stream'};
policy = struct('UpdateInterval', 0.01, 'MemoryInterval', 0.05);
[reference, referenceReport] = runDiffusion(problem, space, dt, finalTime, 0, stream, policy);
for mode = 1:3
    runDiffusion(problem, space, dt, finalTime, mode, stream, policy);
end
publicSeconds = zeros(repetitions, numel(publicModes));
snapshotCounts = zeros(size(publicSeconds));
publicSteps = zeros(size(publicSeconds));
publicDifference = zeros(size(publicSeconds));
textBytes = zeros(size(publicSeconds));
memoryCounts = zeros(size(publicSeconds));
memoryAvailable = false(size(publicSeconds));
sampledMaxBytes = NaN(size(publicSeconds));
runtimeReports = cell(size(publicSeconds));
lastSnapshots = cell(size(publicSeconds));
for repetition = 1:repetitions
    for mode = 1:numel(publicModes)
        clock = tic;
        [solution, report, count, bytes, lastSnapshot] = runDiffusion( ...
            problem, space, dt, finalTime, mode-1, stream, policy);
        publicSeconds(repetition, mode) = toc(clock);
        assert(isequaln(solution, reference) && sameEvolution(report.Time, referenceReport.Time), ...
            'mdemat:benchmark:observationStudy:EvolutionChanged', ...
            'The runtime observation mode changed accepted numerical results.');
        snapshotCounts(repetition, mode) = count;
        publicSteps(repetition, mode) = report.Time.Steps;
        publicDifference(repetition, mode) = max(abs(solution.U(:)-reference.U(:)));
        textBytes(repetition, mode) = bytes;
        lastSnapshots{repetition, mode} = lastSnapshot;
        runtimeReports{repetition, mode} = struct();
        if isfield(report, 'Runtime')
            runtimeReports{repetition, mode} = report.Runtime;
            memoryCounts(repetition, mode) = report.Runtime.Memory.SampleCount;
            memoryAvailable(repetition, mode) = report.Runtime.Memory.Available;
            sampledMaxBytes(repetition, mode) = report.Runtime.Memory.SampledMaxBytes;
        end
    end
end
fclose(stream);
clear streamGuard
logDescription = dir(logFile);

%% Exact scientific-table identity, including undefined observed orders.
tables = assessmentTables();
metadata = struct('Study', 'benchmark/observationStudy', ...
    'Reference', 'Controlled table protocol values; no PDE accuracy claim');
tableDirectory = fullfile(folder, 'tables');
[restored, manifest] = roundtripTables(tableDirectory, tables, metadata);
assert(isequaln(restored, tables) && isequaln(manifest.Metadata, metadata), ...
    'mdemat:benchmark:observationStudy:TableIdentity', 'The untimed table oracle failed.');
tableSeconds = zeros(repetitions, 1);
tableBytes = zeros(repetitions, 1);
for repetition = 1:repetitions
    clock = tic;
    [restored, manifest] = roundtripTables(tableDirectory, tables, metadata);
    tableSeconds(repetition) = toc(clock);
    assert(isequaln(restored, tables) && isequaln(manifest.Metadata, metadata), ...
        'mdemat:benchmark:observationStudy:TableIdentity', 'Exact scientific table identity changed.');
    completion = dir(manifest.ManifestFile);
    tableBytes(repetition) = sum([manifest.Files.Bytes])+completion.bytes;
end
generic = struct('Modes', {genericModes}, 'Seconds', genericSeconds, ...
    'MedianSeconds', median(genericSeconds, 1), ...
    'PairedDifferenceSeconds', genericSeconds(:, 2)-genericSeconds(:, 1), ...
    'SnapshotCount', genericCounts, 'AcceptedSteps', genericSteps, ...
    'MaximumCoefficientDifference', genericDifference, 'Equivalent', true, ...
    'LastEvents', {genericLastEvents});
public = struct('Modes', {publicModes}, 'Seconds', publicSeconds, ...
    'MedianSeconds', median(publicSeconds, 1), ...
    'PairedDifferenceSeconds', publicSeconds(:, 2:end)-publicSeconds(:, 1), ...
    'Contrasts', struct('TrackerAndCallbackSeconds', publicSeconds(:, 2)-publicSeconds(:, 1), ...
        'SamplingSeconds', publicSeconds(:, 3)-publicSeconds(:, 2), ...
        'BorrowedTextSeconds', publicSeconds(:, 4)-publicSeconds(:, 3)), ...
    'SnapshotCount', snapshotCounts, 'AcceptedSteps', publicSteps, ...
    'MaximumCoefficientDifference', publicDifference, 'Equivalent', true, ...
    'TextBytes', textBytes, 'TemporaryLogBytesIncludingWarmup', logDescription.bytes, ...
    'RuntimeReports', {runtimeReports}, 'MemorySampleCount', memoryCounts, ...
    'MemoryAvailable', memoryAvailable, 'SampledMaxBytes', sampledMaxBytes, ...
    'LastSnapshots', {lastSnapshots}, 'MemoryEnabledByMode', [false, false, true, true], ...
    'Policy', policy);
tableIO = struct('Seconds', tableSeconds, 'MedianSeconds', median(tableSeconds), ...
    'FileBytesIncludingManifest', tableBytes, 'ExactIdentity', true, ...
    'Scope', 'Complete staged write, hash verification and native table reconstruction');
study = struct('Schema', 'mdemat.observationStudy', 'Version', 1, ...
    'ExecutionStatus', 'COMPLETED', 'Options', options, ...
    'Inputs', struct('TimeStep', dt, 'FinalTime', finalTime, 'SpatialCells', 4, ...
        'SpatialBasisOrder', 3, 'WarmupPerMode', 1), ...
    'GenericODE', generic, 'PublicDiffusion', public, 'TableIO', tableIO, ...
    'Environment', mdemat.utils.environment.describe(), ...
    'TimingScope', 'Whole warmed solver calls; assembly included for public diffusion; validation excluded', ...
    'MemoryScope', 'Current MATLAB process, throttled samples plus forced boundary samples; not actual peak', ...
    'PerformanceClaims', 'Descriptive paired measurements only; no speed claim or machine-dependent threshold');
if strlength(options.OutputDirectory) > 0
    saveStudy(options.OutputDirectory, study, tables, metadata, options.Overwrite);
end
end

function [value, report, count, lastEvent] = runLinear(observe, dt, finalTime)
count = 0;
lastEvent = struct();
callback = [];
if observe, callback = @snapshot; end
[value, report] = mdemat.common.dae.structured.integrateLinear([1; -0.5], ...
    mdemat.common.dae.structured.BeIntegrator(finalTime), dt=dt, ...
    linear=diag([-1, -2]), callback=callback);
    function snapshot(event)
        count = count+1;
        lastEvent = event;
    end
end

function [solution, report, count, bytes, lastSnapshot] = runDiffusion(problem, space, dt, finalTime, mode, stream, policy)
count = 0;
lastSnapshot = struct();
runtime = struct();
if mode > 0
    runtime = struct('Level', double(mode == 3), 'Callback', @snapshot, ...
        'UpdateInterval', policy.UpdateInterval, 'MemoryInterval', policy.MemoryInterval, ...
        'MemoryEnabled', mode >= 2, 'File', stream, 'Style', 'lines');
end
before = ftell(stream);
[solution, report] = mdemat.application.parabolic.solveDiffusion( ...
    problem, space, mdemat.common.dae.structured.BeIntegrator(finalTime), dt=dt, runtime=runtime);
bytes = ftell(stream)-before;
    function snapshot(value)
        count = count+1;
        lastSnapshot = value;
    end
end

function valid = sameEvolution(actual, expected)
valid = actual.Completed && expected.Completed && actual.FinalTime == expected.FinalTime && ...
    actual.Steps == expected.Steps && isequaln(actual.StepSizes, expected.StepSizes);
end

function tables = assessmentTables()
scales = [0.5; 0.25; 0.125];
errors = [0.25; 0.0625; 0];
rates = mdemat.utils.analyze.convergenceRates(scales, errors);
value = table(scales, errors, [NaN; rates.LocalRates], ...
    'VariableNames', {'Scale', 'L2Error', 'ObservedOrder'});
value.Properties.UserData = struct('Field', 'u', 'ComponentIds', [3, 1], ...
    'SpatialNorm', 'L2', 'ComponentNorm', 'sequence', 'Comparison', 'exact', ...
    'Reference', 'Controlled protocol values', 'Defined', [false; rates.Defined], ...
    'Finite', [false; rates.Finite]);
value.ExactInteger = repmat(bitshift(uint64(1), 60)+uint64(3), 3, 1);
value.Complex = [1+2i; -3i; 0];
value.Sparse = sparse([1, 0; 0, 2; 3, 0]);
tables = struct('u_selected_sequence', value);
end

function [restored, manifest] = roundtripTables(directory, tables, metadata)
manifest = mdemat.utils.io.writeTables(directory, tables, metadata=metadata, ...
    createDirectory=true, overwrite=true);
[restored, manifest] = mdemat.utils.io.readTables(manifest.ManifestFile);
end

function saveStudy(directory, study, tables, metadata, overwrite)
targets = {'observation-study.json', 'assessment_001.csv', ...
    'assessment_tables.mat', 'assessment_manifest.json'};
for index = 1:numel(targets)
    file = fullfile(directory, targets{index});
    if isfolder(file) || isfile(file) && ~overwrite
        error('mdemat:benchmark:observationStudy:FileExists', 'Refusing to replace %s.', file);
    end
end
manifest = mdemat.utils.io.writeTables(directory, tables, metadata=metadata, ...
    createDirectory=true, overwrite=overwrite);
mdemat.utils.io.writeRecord(fullfile(fileparts(manifest.ManifestFile), 'observation-study.json'), ...
    study, createDirectory=true, overwrite=overwrite);
end

function closeStream(stream)
if any(openedFiles == stream), fclose(stream); end
end

function removeFolder(folder)
if isfolder(folder), rmdir(folder, 's'); end
end
