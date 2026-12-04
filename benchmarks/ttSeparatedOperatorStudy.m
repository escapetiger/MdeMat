function result = ttSeparatedOperatorStudy(options)
%TTSEPARATEDOPERATORSTUDY Explicit optional native-TT linear-operator pilot.
%   Y = X times_1 A1 ... times_d Ad + X times_1 B1 ... times_d Bd.
%   A deterministic complex four-mode field has a singleton mode. Independent
%   Kronecker references verify action, sampling, physical product metrics,
%   native rounding and pure-record restart. A rank cap can defeat tolerance.
%   This is a bounded algebra study, not a PDE/HT/tt_matrix solver claim.
%   The reviewed checkout backend is loaded only for this call. No setup.m,
%   MEX, QTT, dense-to-TT import, hidden materialization or default-path change.
arguments
    options.backendRoot (1, 1) string = ""
    options.tolerance (1, 1) double {mustBeFinite, mustBePositive} = 1e-12
    options.rankCap (1, 1) double {mustBeFinite, mustBePositive, mustBeInteger} = 8
    options.maxDenseEntries (1, 1) double {mustBeFinite, mustBePositive, mustBeInteger} = 4096
    options.outputFile (1, 1) string = ""
end
projectRoot = fileparts(fileparts(mfilename('fullpath')));
if options.backendRoot == ""
    options.backendRoot = fullfile(projectRoot, 'third_party', 'tt_toolbox', 'src');
end
backendRoot = char(options.backendRoot);
assert(isfolder(fullfile(backendRoot, '@tt_tensor')), ...
    'mdemat:lowrank:MissingTTBackend', 'Specify the reviewed TT subset source root.');
provenanceFile = fullfile(fileparts(backendRoot), 'provenance.json');
assert(isfile(provenanceFile), 'mdemat:lowrank:UnverifiedTTBackend', ...
    'The pilot requires pinned source provenance beside the backend.');
provenance = jsondecode(fileread(provenanceFile));
verifySources(fileparts(backendRoot), provenance);
source = struct('Repository', provenance.repository, 'Commit', provenance.commit, ...
    'License', provenance.license);
oldPath = path;
pathGuard = onCleanup(@() path(oldPath));
oldRng = rng;
rngGuard = onCleanup(@() rng(oldRng));
addpath(backendRoot, fullfile(backendRoot, 'core'));
constructor = strrep(lower(which('tt_tensor')), '/', '\');
assert(startsWith(constructor, strrep(lower(backendRoot), '/', '\')), ...
    'mdemat:lowrank:UnverifiedTTBackend', 'A different TT constructor shadows the pinned subset.');

shape = [3, 4, 1, 2];
assert(prod(shape) <= options.maxDenseEntries, 'mdemat:lowrank:TTDenseBudgetExceeded', ...
    'The explicitly requested dense reference exceeds maxDenseEntries.');
dimension = numel(shape);
first = cell(1, dimension); second = cell(1, dimension);
cores = cell(1, dimension); left = cell(1, dimension); right = cell(1, dimension);
metrics = cell(1, dimension); whitening = cell(1, dimension);
coefficient = 0.3-0.7i;
for axis = 1:dimension
    index = (1:shape(axis)).';
    first{axis} = 1+sin((axis+0.2)*index)+0.2i*cos(index+axis);
    second{axis} = cos((axis+0.7)*index)+0.6i*sin(index+0.3*axis);
    if axis == 1
        cores{axis} = reshape([first{axis}, coefficient*second{axis}], 1, shape(axis), 2);
    elseif axis == dimension
        cores{axis} = reshape([first{axis}.'; second{axis}.'], 2, shape(axis), 1);
    else
        core = zeros(2, shape(axis), 2);
        core(1, :, 1) = first{axis}.';
        core(2, :, 2) = second{axis}.';
        cores{axis} = core;
    end
    n = shape(axis);
    left{axis} = diag(1+index/(n+axis))+0.07i*ones(n);
    right{axis} = diag((-1).^index/(axis+2))+0.03*triu(ones(n), 1);
    rootMetric = diag(1+0.1*index)+0.02i*triu(ones(n), 1);
    metrics{axis} = rootMetric'*rootMetric;
    whitening{axis} = chol(metrics{axis});
end
input = cell2core(tt_tensor(), cores);
inputReference = tensorProduct(first)+coefficient*tensorProduct(second);
action = applyModes(input, left, false)+applyModes(input, right, false);
reference = (tensorProduct(left)+tensorProduct(right))*inputReference;
actual = full(action);
relativeActionError = norm(actual-reference)/norm(reference);
assert(relativeActionError < 2e-13, 'mdemat:lowrank:TTPilotAction', ...
    'TT separated action disagrees with the independent Kronecker reference.');

% ModeOrder maps core axes to canonical physical-axis identities. A physical
% sample is translated through this map before the native indexed contraction.
axes = {'x', 'v', 'mu', 'energy'};
modeOrder = [2, 1, 4, 3];
canonicalPoint = [3, 2, 2, 1];
point = canonicalPoint(modeOrder);
linearPoint = sub2ind(shape, point(1), point(2), point(3), point(4));
sampleError = abs(action(point)-reference(linearPoint));
metric = tensorProduct(metrics);
whiteningMatrix = tensorProduct(whitening);
physicalNorm = norm(whiteningMatrix*reference);
metricNorm = sqrt(real(reference'*metric*reference));
white = applyModes(action, whitening, false);
nativePhysicalNorm = norm(white);
assert(abs(nativePhysicalNorm-physicalNorm) <= 2e-13*physicalNorm && ...
    abs(metricNorm-physicalNorm) <= 2e-13*physicalNorm, ...
    'mdemat:lowrank:TTPilotMetric', 'Complex product-metric contractions disagree.');

roundedWhite = round(white, options.tolerance, options.rankCap);
rounded = applyModes(roundedWhite, whitening, true);
roundedReference = full(rounded);
error = roundedReference-reference;
relativeError = norm(whiteningMatrix*error)/physicalNorm;
capOne = applyModes(round(white, options.tolerance, 1), whitening, true);
capError = full(capOne)-reference;
capRelativeError = norm(whiteningMatrix*capError)/physicalNorm;
record = mdemat.data.lowrank.snapshotTt(rounded, axes=axes, modeOrder=modeOrder, ...
    modeMetrics=metrics, provenance=source);
[restored, context] = mdemat.data.lowrank.restoreTt(record);
restartError = norm(full(restored)-roundedReference);
assert(isequal(context.Axes, axes) && isequal(context.ModeOrder, modeOrder) && ...
    record.Shape(3) == 1 && restartError == 0, 'mdemat:lowrank:TTPilotRestart', ...
    'Numeric TT restart lost values, singleton modes or physical identity.');

bad = record; bad.ModeOrder = [1, 1, 3, 4];
permutationRejected = rejects(@() mdemat.data.lowrank.restoreTt(bad), ...
    'mdemat:lowrank:InvalidTTRecord');
bad = record; bad.Shape(1) = bad.Shape(1)+1;
shapeRejected = rejects(@() mdemat.data.lowrank.restoreTt(bad), ...
    'mdemat:lowrank:InvalidTTRecord');
bad = record; bad.Cores{2} = cat(1, bad.Cores{2}, bad.Cores{2});
rankRejected = rejects(@() mdemat.data.lowrank.restoreTt(bad), ...
    'mdemat:lowrank:InvalidTTRecord');
bad = record; bad.ModeMetrics{1}(1, 1) = -1;
metricRejected = rejects(@() mdemat.data.lowrank.restoreTt(bad), ...
    'mdemat:lowrank:InvalidTTRecord');
budgetRejected = rejects(@() mdemat.data.lowrank.restoreTt(record, maxBytes=1), ...
    'mdemat:lowrank:TTBudgetExceeded');
assert(permutationRejected && shapeRejected && rankRejected && metricRejected && budgetRejected, ...
    'mdemat:lowrank:TTPilotValidation', 'A malformed or over-budget TT record was accepted.');
rankVector = rounded.r(:).';
capVector = capOne.r(:).';
corePayload = record.Cores;
coreEntries = sum(cellfun(@numel, corePayload));
summary = struct('Schema', 'MdeMat.ttSeparatedOperatorStudy', 'Version', 1, ...
    'Release', version('-release'), 'Computer', computer, 'Source', source, ...
    'Shape', shape, 'Axes', {axes}, 'ModeOrder', modeOrder, ...
    'RelativeActionError', relativeActionError, 'SampleAbsoluteError', sampleError, ...
    'PhysicalNorm', physicalNorm, 'NativePhysicalNorm', nativePhysicalNorm, ...
    'Tolerance', options.tolerance, 'RankCap', options.rankCap, 'Ranks', rankVector, ...
    'RelativeCompressionError', relativeError, 'ToleranceMet', relativeError <= options.tolerance, ...
    'CapOneRanks', capVector, 'CapOneRelativeError', capRelativeError, ...
    'CapOneToleranceMet', capRelativeError <= options.tolerance, 'RestartError', restartError, ...
    'PermutationRejected', permutationRejected, 'ShapeRejected', shapeRejected, ...
    'RankRejected', rankRejected, 'MetricRejected', metricRejected, 'BudgetRejected', budgetRejected, ...
    'CorePayloadEntries', coreEntries, 'DenseReferenceEntries', prod(shape), ...
    'DenseReferenceScope', 'Explicit bounded pilot reference; not an algorithm fallback', ...
    'MemoryScope', 'Core entries only; excludes metrics, operators, backend work and reference arrays');
clear pathGuard rngGuard;
summary.PathRestored = isequal(path, oldPath);
summary.RngRestored = isequal(rng, oldRng);
result = struct('Summary', summary, 'Record', record);
if options.outputFile ~= ""
    mdemat.utils.io.writeRecord(options.outputFile, summary);
end
end

function output = applyModes(input, matrices, solve)
% Act only on physical core indices; no full tensor or Kronecker matrix.
cores = core2cell(input);
for axis = 1:numel(cores)
    core = cores{axis};
    leftRank = size(core, 1); modeSize = size(core, 2); rightRank = size(core, 3);
    unfolded = reshape(permute(core, [2, 1, 3]), modeSize, []);
    if solve
        unfolded = matrices{axis}\unfolded;
    else
        unfolded = matrices{axis}*unfolded;
    end
    cores{axis} = permute(reshape(unfolded, size(matrices{axis}, 1), ...
        leftRank, rightRank), [2, 1, 3]);
end
output = cell2core(tt_tensor(), cores);
end

function product = tensorProduct(factors)
% Column-major vectorization: mode one is the fastest coordinate.
product = factors{1};
for axis = 2:numel(factors)
    product = kron(factors{axis}, product);
end
end

function matched = rejects(operation, identifier)
matched = false;
try
    operation();
catch failure
    if strcmp(failure.identifier, identifier), matched = true; else, rethrow(failure); end
end
end

function verifySources(root, provenance)
expected = '40d0d9dbef4195155be52730d4f30ca2ecf7b74e';
assert(strcmp(provenance.commit, expected) && strcmp(provenance.license, 'MIT'), ...
    'mdemat:lowrank:UnverifiedTTBackend', 'The pilot source revision is not the reviewed snapshot.');
for index = 1:numel(provenance.files)
    source = provenance.files(index);
    file = fullfile(root, source.path);
    handle = fopen(file, 'rb');
    assert(handle >= 0, 'mdemat:lowrank:UnverifiedTTBackend', 'Missing backend file: %s.', file);
    guard = onCleanup(@() fclose(handle));
    bytes = fread(handle, Inf, '*uint8');
    digest = java.security.MessageDigest.getInstance('SHA-256');
    digest.update(bytes);
    raw = reshape(typecast(digest.digest(), 'uint8'), 1, []);
    hex = reshape(lower(dec2hex(raw, 2)).', 1, []);
    assert(strcmp(hex, source.sha256), 'mdemat:lowrank:UnverifiedTTBackend', ...
        'Backend source identity changed: %s.', file);
    clear guard;
end
end
