function result = htSeparatedOperatorStudy(options)
%HTSEPARATEDOPERATORSTUDY Explicit native-HT algebra and numeric-restart study.
%   Y = X times_1 A1 ... times_d Ad + X times_1 B1 ... times_d Bd.
%   A complex four-mode field uses an unbalanced dimension tree and a singleton
%   mode. Bounded Kronecker references independently check action, physical
%   product metrics, whitening/native truncation and triangular unwhitening.
%   Node ranks and rank-cap error are reported separately from tolerance.
%   The reviewed optional backend is scoped to this call. No dense fallback,
%   backend registry, persistent path change or PDE convergence claim is made.
arguments
    options.backendRoot (1, 1) string = ""
    options.tolerance (1, 1) double {mustBeFinite, mustBePositive} = 1e-12
    options.rankCap (1, 1) double {mustBeFinite, mustBePositive, mustBeInteger} = 8
    options.maxDenseEntries (1, 1) double {mustBeFinite, mustBePositive, mustBeInteger} = 4096
    options.outputFile (1, 1) string = ""
end
projectRoot = fileparts(fileparts(mfilename('fullpath')));
if options.backendRoot == ""
    options.backendRoot = fullfile(projectRoot, 'third_party', 'htucker', 'src');
end
backendRoot = char(options.backendRoot);
[resolved, attributes] = fileattrib(backendRoot);
assert(resolved && isscalar(attributes) && attributes.directory, ...
    'mdemat:lowrank:MissingHTBackend', 'Specify one existing htucker source directory.');
backendRoot = attributes.Name;
assert(isfolder(fullfile(backendRoot, '@htensor')), ...
    'mdemat:lowrank:MissingHTBackend', 'Specify the reviewed htucker source root.');
provenanceFile = fullfile(fileparts(backendRoot), 'provenance.json');
assert(isfile(provenanceFile), 'mdemat:lowrank:UnverifiedHTBackend', ...
    'The study requires pinned source provenance beside the backend.');
manifestDigest = '3b7e9caa3c34201b890e952752b108573cecac81233a4bc58990cdff083cad5e';
assert(strcmp(fileDigest(provenanceFile), manifestDigest), ...
    'mdemat:lowrank:UnverifiedHTBackend', 'The pinned provenance file identity changed.');
provenance = jsondecode(fileread(provenanceFile));
verifySources(fileparts(backendRoot), backendRoot, provenance);
source = struct('Repository', provenance.repository, 'Version', provenance.version, ...
    'ArchiveSHA256', provenance.archive.sha256, 'License', provenance.license);
oldPath = path;
pathGuard = onCleanup(@() path(oldPath));
oldRng = rng;
rngGuard = onCleanup(@() rng(oldRng));
addpath(backendRoot);
constructor = normalizePath(which('htensor'));
assert(startsWith(constructor, [normalizePath(backendRoot), '/']), ...
    'mdemat:lowrank:UnverifiedHTBackend', 'A different htensor shadows the pinned backend.');

shape = [3, 4, 1, 2];
assert(prod(shape) <= options.maxDenseEntries, 'mdemat:lowrank:HTDenseBudgetExceeded', ...
    'The explicitly requested dense reference exceeds maxDenseEntries.');
% Root order is [mode3, mode1, mode4, mode2], deliberately distinct from both
% native mode order and physical axis order. Native full must undo that order.
children = [2, 3; 0, 0; 4, 5; 0, 0; 6, 7; 0, 0; 0, 0];
dimToNode = [4, 7, 2, 6];
dimension = numel(shape);
first = cell(1, dimension); second = cell(1, dimension); factors = cell(1, dimension);
left = cell(1, dimension); right = cell(1, dimension);
metrics = cell(1, dimension); whitening = cell(1, dimension);
coefficient = 0.3-0.7i;
for mode = 1:dimension
    index = (1:shape(mode)).';
    first{mode} = 1+sin((mode+0.2)*index)+0.2i*cos(index+mode);
    second{mode} = cos((mode+0.7)*index)+0.6i*sin(index+0.3*mode);
    factors{mode} = [first{mode}, second{mode}];
    n = shape(mode);
    left{mode} = diag(1+index/(n+mode))+0.07i*ones(n);
    right{mode} = diag((-1).^index/(mode+2))+0.03*triu(ones(n), 1);
    rootMetric = diag(1+0.1*index)+0.02i*triu(ones(n), 1);
    metrics{mode} = rootMetric'*rootMetric;
    whitening{mode} = chol(metrics{mode});
end
factors{1}(:, 2) = coefficient*factors{1}(:, 2);
input = htensor(factors, children, dimToNode);
inputReference = tensorProduct(first)+coefficient*tensorProduct(second);
action = ttm(input, left)+ttm(input, right);
reference = (tensorProduct(left)+tensorProduct(right))*inputReference;
actual = full(action);
relativeActionError = norm(actual(:)-reference)/norm(reference);
assert(relativeActionError < 2e-13, 'mdemat:lowrank:HTStudyAction', ...
    'HT separated action disagrees with the independent Kronecker reference.');

axes = {'x', 'v', 'mu', 'energy'};
modeOrder = [2, 1, 4, 3];
canonicalPoint = [3, 2, 2, 1];
point = canonicalPoint(modeOrder);
linearPoint = sub2ind(shape, point(1), point(2), point(3), point(4));
sampleError = abs(action(point(1), point(2), point(3), point(4))-reference(linearPoint));
metric = tensorProduct(metrics);
whiteningMatrix = tensorProduct(whitening);
physicalNorm = norm(whiteningMatrix*reference);
metricNorm = sqrt(real(reference'*metric*reference));
white = ttm(action, whitening);
% Orthogonalization avoids the Gram-square cancellation path in native norm.
nativePhysicalNorm = norm(orthog(white));
assert(abs(nativePhysicalNorm-physicalNorm) <= 2e-13*physicalNorm && ...
    abs(metricNorm-physicalNorm) <= 2e-13*physicalNorm, ...
    'mdemat:lowrank:HTStudyMetric', 'Complex product-metric contractions disagree.');

roundedWhite = truncate_std(white, struct('rel_eps', options.tolerance, 'max_rank', options.rankCap));
rounded = solveModes(roundedWhite, whitening);
roundedReference = full(rounded);
error = roundedReference(:)-reference;
relativeError = norm(whiteningMatrix*error)/physicalNorm;
capOne = solveModes(truncate_std(white, struct('rel_eps', options.tolerance, 'max_rank', 1)), whitening);
capFull = full(capOne);
capRelativeError = norm(whiteningMatrix*(capFull(:)-reference))/physicalNorm;
record = mdemat.data.lowrank.snapshotHt(rounded, axes=axes, modeOrder=modeOrder, ...
    modeMetrics=metrics, provenance=source);
[restored, context] = mdemat.data.lowrank.restoreHt(record);
restoredReference = full(restored);
restartError = norm(restoredReference(:)-roundedReference(:));
treePreserved = isequal(record.Children, children) && isequal(record.DimToNode, dimToNode) && ...
    isequal(restored.children, children) && isequal(restored.dim2ind, dimToNode);
assert(isequal(context.Axes, axes) && isequal(context.ModeOrder, modeOrder) && ...
    record.Shape(3) == 1 && restartError == 0 && treePreserved, ...
    'mdemat:lowrank:HTStudyRestart', 'HT restart lost tree, values or physical mode identity.');

bad = record; bad.ModeOrder = [1, 1, 3, 4];
permutationRejected = rejects(@() mdemat.data.lowrank.restoreHt(bad), ...
    'mdemat:lowrank:InvalidHTRecord');
bad = record; bad.Children(5, 1) = 3;
treeRejected = rejects(@() mdemat.data.lowrank.restoreHt(bad), ...
    'mdemat:lowrank:InvalidHTRecord');
bad = record; bad.DimToNode(2) = bad.DimToNode(1);
leafMapRejected = rejects(@() mdemat.data.lowrank.restoreHt(bad), ...
    'mdemat:lowrank:InvalidHTRecord');
bad = record; bad.LeafBases{dimToNode(1)} = cat(2, ...
    bad.LeafBases{dimToNode(1)}, bad.LeafBases{dimToNode(1)});
rankRejected = rejects(@() mdemat.data.lowrank.restoreHt(bad), ...
    'mdemat:lowrank:InvalidHTRecord');
bad = record; bad.ModeMetrics{1}(1, 1) = -1;
metricRejected = rejects(@() mdemat.data.lowrank.restoreHt(bad), ...
    'mdemat:lowrank:InvalidHTRecord');
budgetRejected = rejects(@() mdemat.data.lowrank.restoreHt(record, maxBytes=1), ...
    'mdemat:lowrank:HTBudgetExceeded');
assert(permutationRejected && treeRejected && leafMapRejected && rankRejected && ...
    metricRejected && budgetRejected, 'mdemat:lowrank:HTStudyValidation', ...
    'A malformed or over-budget HT record was accepted.');
nodeRanks = rank(rounded);
capRanks = rank(capOne);
payloadEntries = sum(cellfun(@numel, record.LeafBases))+sum(cellfun(@numel, record.Transfers));
summary = struct('Schema', 'MdeMat.htSeparatedOperatorStudy', 'Version', 1, ...
    'Release', version('-release'), 'Computer', computer, 'Source', source, ...
    'Shape', shape, 'Axes', {axes}, 'ModeOrder', modeOrder, ...
    'Children', children, 'DimToNode', dimToNode, 'TreePreserved', treePreserved, ...
    'RelativeActionError', relativeActionError, 'SampleAbsoluteError', sampleError, ...
    'PhysicalNorm', physicalNorm, 'NativePhysicalNorm', nativePhysicalNorm, ...
    'Tolerance', options.tolerance, 'RankCap', options.rankCap, 'NodeRanks', nodeRanks, ...
    'RelativeCompressionError', relativeError, 'ToleranceMet', relativeError <= options.tolerance, ...
    'CapOneNodeRanks', capRanks, 'CapOneRelativeError', capRelativeError, ...
    'CapOneToleranceMet', capRelativeError <= options.tolerance, 'RestartError', restartError, ...
    'PermutationRejected', permutationRejected, 'TreeRejected', treeRejected, ...
    'LeafMapRejected', leafMapRejected, 'RankRejected', rankRejected, ...
    'MetricRejected', metricRejected, 'BudgetRejected', budgetRejected, ...
    'PayloadEntries', payloadEntries, 'DenseReferenceEntries', prod(shape), ...
    'DenseReferenceScope', 'Explicit bounded study reference; not an algorithm fallback', ...
    'MemoryScope', 'Leaf/transfer entries only; excludes metrics, operators, backend work and references');
clear pathGuard rngGuard;
summary.PathRestored = isequal(path, oldPath);
summary.RngRestored = isequal(rng, oldRng);
result = struct('Summary', summary, 'Record', record);
if options.outputFile ~= ""
    mdemat.utils.io.writeRecord(options.outputFile, summary);
end
end

function output = solveModes(input, matrices)
% Reconstruct with triangular solves on leaf bases; never invert metrics.
bases = input.U;
for mode = 1:numel(matrices)
    node = input.dim2ind(mode);
    bases{node} = matrices{mode}\bases{node};
end
output = htensor(input.children, input.dim2ind, bases, input.B, false);
end

function product = tensorProduct(factors)
% Column-major vectorization: native mode one is the fastest coordinate.
product = factors{1};
for mode = 2:numel(factors)
    product = kron(factors{mode}, product);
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

function verifySources(root, backendRoot, provenance)
expected = '5cae5f7a7d67b1c0d1a30f0f9fa1160defa91412b7f63dd056591421951a79bc';
assert(strcmp(provenance.version, '1.2') && strcmp(provenance.license, 'BSD-2-Clause') && ...
    strcmp(provenance.archive.sha256, expected), ...
    'mdemat:lowrank:UnverifiedHTBackend', 'The backend is not the reviewed htucker archive.');
% A hash allowlist is insufficient if an additional .p or MATLAB source can
% shadow reviewed code. Match every file, including examples and resources.
entries = dir(fullfile(backendRoot, '**', '*'));
entries = entries(~[entries.isdir]);
actualFiles = cell(1, numel(entries));
prefix = [normalizePath(root), '/'];
for index = 1:numel(entries)
    absolute = normalizePath(fullfile(entries(index).folder, entries(index).name));
    assert(startsWith(absolute, prefix), 'mdemat:lowrank:UnverifiedHTBackend', ...
        'A backend file is outside the reviewed source directory.');
    actualFiles{index} = absolute(numel(prefix)+1:end);
end
expectedFiles = cellfun(@normalizePath, {provenance.files.path}, UniformOutput=false);
assert(isequal(sort(actualFiles), sort(expectedFiles)), ...
    'mdemat:lowrank:UnverifiedHTBackend', 'The complete backend file membership changed.');
for index = 1:numel(provenance.files)
    source = provenance.files(index);
    file = fullfile(root, source.path);
    assert(strcmp(fileDigest(file), source.sha256), 'mdemat:lowrank:UnverifiedHTBackend', ...
        'Backend source identity changed: %s.', file);
end
assert(strcmp(fileDigest(fullfile(root, provenance.licenseFile)), provenance.licenseSHA256), ...
    'mdemat:lowrank:UnverifiedHTBackend', 'The included htucker license identity changed.');
assert(strcmp(fileDigest(fullfile(root, 'LICENSE')), provenance.licenseSHA256), ...
    'mdemat:lowrank:UnverifiedHTBackend', 'The distributed htucker license identity changed.');
end

function digestText = fileDigest(file)
handle = fopen(file, 'rb');
assert(handle >= 0, 'mdemat:lowrank:UnverifiedHTBackend', 'Missing backend file: %s.', file);
guard = onCleanup(@() fclose(handle));
bytes = fread(handle, Inf, '*uint8');
digest = java.security.MessageDigest.getInstance('SHA-256');
digest.update(bytes);
raw = reshape(typecast(digest.digest(), 'uint8'), 1, []);
digestText = reshape(lower(dec2hex(raw, 2)).', 1, []);
end

function normalized = normalizePath(value)
normalized = strrep(value, '\', '/');
if ispc, normalized = lower(normalized); end
while endsWith(normalized, '/'), normalized(end) = []; end
end
