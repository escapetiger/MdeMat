function report = dataStructureStudy(options)
%DATASTRUCTURESTUDY Check answers and measure current supporting-data costs.
%   Warmed repeated wall times describe this process and input only. Numeric
%   payload bytes exclude MATLAB object overhead, process memory and temporary
%   peaks. This is not a claim that deleting an abstraction improves speed.
arguments
    options.repetitions (1, 1) double {mustBeInteger, mustBePositive, mustBeFinite} = 7
end
inner = [1, 2; -3, 0.5; 2, 1]; outer = [2, -1, 4; 1, 3, -2];
f = mdemat.data.function.Composition(mdemat.data.function.Linear(outer), ...
    mdemat.data.function.Linear(inner));
x = reshape(linspace(-2, 3, 4000), 2, []);
exact = repmat(outer*inner, 1, 1, size(x, 2));
j = f.jacobian(x);
derivativeError = norm(j(:)-exact(:));

indexer = mdemat.data.index.MultiIndexer(shape=[31, 47, 19]);
ids = unique(round(linspace(1, prod(indexer.Shape), 2000))).';
multi = indexer.linearToMulti(ids);
indexExact = isequal(indexer.multiToLinear(multi), ids);

mesh = mdemat.data.mesh.Grid.uniform([-2, 3, -1, 2], [40, 60]);
selected = [1, 2, 79, 1200, 2400]; nodes = [-0.4, 0.2, -0.1; 0.3, -0.2, 0.4];
samples = mesh.collocate(nodes, selected);
gridIndexer = mdemat.data.index.MultiIndexer(shape=mesh.Resolution);
cells = gridIndexer.linearToMulti(selected(:));
expected = zeros(2, numel(selected)*size(nodes, 2));
for k = 1:numel(selected)
    expected(:, (k-1)*size(nodes, 2)+(1:size(nodes, 2))) = ...
        [-2; -1]+(cells(k, :).'-0.5+nodes).*[5/40; 3/60];
end
sampleError = norm(samples-expected, 'fro');

u = [1, 1+1e-8]; s = diag([1, -1]); v = [1, 1];
factors = mdemat.data.lowrank.MatrixFactors(u, s, v);
normReference = abs(factors.materialize());
normError = abs(mdemat.common.lowrank.weightedNorm(factors)-normReference);
vertices = {1:7, 1:5};
edges = {[(1:6).', (2:7).'], [(1:4).', (2:5).']};
graph = mdemat.data.mesh.SeparableGraph(vertices, edges);
expanded = graph.full();
graphExact = expanded.NVertices == 35 && expanded.NEdges == 58;
assert(derivativeError == 0 && indexExact && sampleError < 1e-12 && ...
    normError < 1e-14 && graphExact, 'mdemat:study:DataAccuracy', ...
    'Independent data-study checks failed before timing.');

operations = {@() f.jacobian(x), @() indexer.multiToLinear(multi), ...
    @() mesh.collocate(nodes, selected), @() graph.full(), @() mdemat.common.lowrank.weightedNorm(factors)};
names = {'jacobian', 'indexLookup', 'selectedMeshSampling', 'productGraphExpansion', 'stableFactorNorm'};
timings = struct();
for k = 1:numel(operations)
    operation = operations{k};
    for warmup = 1:3, operation(); end
    elapsed = zeros(1, options.repetitions);
    for r = 1:options.repetitions
        elapsed(r) = timeit(operation);
    end
    timings.(names{k}) = struct('Seconds', elapsed, 'MedianSeconds', median(elapsed));
end
sampleStorage = whos('samples');
report = struct('Release', version('-release'), 'Computer', computer, ...
    'Repetitions', options.repetitions, 'TimingEstimator', 'MATLAB timeit per replicate; three explicit warmups', ...
    'PointCount', size(x, 2), ...
    'GridElements', mesh.NElements, 'SelectedElements', numel(selected), ...
    'DerivativeError', derivativeError, 'IndexExact', indexExact, ...
    'SampleError', sampleError, 'FactorNormError', normError, 'GraphExact', graphExact, ...
    'SelectedOutputBytes', sampleStorage.bytes, ...
    'MemoryScope', 'Selected numeric output only; no process or temporary peak measurement', ...
    'Timings', timings);
end
