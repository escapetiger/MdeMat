function report = benchmarkOwnerBoundaries(options)
%BENCHMARKOWNERBOUNDARIES Paired-source data and physical-owner microkernels.
% Run this identical helper in separate baseline/current MATLAB processes.
% Each sample is an independent TIMEIT estimate with one returned value.
% Setup, mathematical oracles, source hashing and profiling are not timed.
% This study clears the MATLAB profiler and records bounded call summaries.
arguments
    options.repeats (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.repeats,3),mustBeFinite} = 3
    options.outputFile (1,1) string = ""
end

entries = { ...
    'mdemat.data.geometry.Orthotope', ...
    'mdemat.data.function.SeparableFunction', ...
    'mdemat.application.hyperbolic.UwdgScheme', ...
    'mdemat.custom.execution.compute'};
paths = cellfun(@which, entries, UniformOutput=false);
assert(all(~cellfun(@isempty,paths)), 'mdemat:benchmark:MissingSource', ...
    'Start with one complete MdeMat source tree on the MATLAB path.');
toolboxRoot = fileparts(fileparts(fileparts(fileparts(paths{1}))));
for index = 1:numel(paths)
    assert(startsWith(paths{index},[toolboxRoot,filesep],IgnoreCase=ispc), ...
        'mdemat:benchmark:MixedSource', 'Public entries resolve to different source trees.');
end

names = {}; actions = {}; inputs = {}; validations = {}; scopes = {};
for dimension = [2,8,16]
    lower = -ones(1,dimension); upper = 1+(1:dimension)/dimension;
    bounds = reshape([lower;upper],1,[]);
    box = mdemat.data.geometry.Orthotope(bounds);
    action = @() box.Vertices;
    actual = action();
    % An independent binary-string oracle fixes the public vertex ordering.
    digits = (dec2bin(0:2^dimension-1,dimension)-'0').';
    expected = lower(:)+(upper-lower).'.*digits;
    error = max(abs(actual(:)-expected(:)));
    assert(isequal(size(actual),size(expected)) && error<2e-15, ...
        'mdemat:benchmark:VertexOracle', 'Vertices disagree with ordered endpoint choices.');
    names{end+1} = sprintf('orthotope-vertices-d%d',dimension); %#ok<AGROW>
    actions{end+1} = action; %#ok<AGROW>
    inputs{end+1} = struct('Dimension',dimension,'VertexCount',2^dimension, ...
        'OutputShape',size(actual),'DenseDoubleOutputBytes',8*numel(actual)); %#ok<AGROW>
    validations{end+1} = struct('MaximumAbsoluteError',error,'AllFinite',all(isfinite(actual),'all')); %#ok<AGROW>
    scopes{end+1} = 'Retained finite-bounds value object, one complete public Vertices access and returned dense double array. Box construction and binary oracle excluded.'; %#ok<AGROW>
end

first = mdemat.data.function.Linear([1;2],offset=[1;-1]);
second = mdemat.data.function.Linear([3;-1],offset=[.5;2]);
separable = mdemat.data.function.SeparableFunction(factors={first,second},maxOutputBytes=16*1024^2);
x = reshape(linspace(-1,1,512),1,16,32);
y = reshape(linspace(-.5,.5,256),1,8,32);
points = {x,y};
reference = kron([x(:).'+1;2*x(:).'-1],[3*y(:).'+.5;2-y(:).']);
derivative = kron([1;2]*ones(1,numel(x)),[3;-1]*ones(1,numel(y)));
for kind = 1:2
    if kind==1
        action = @() separable.eval(points); expected = reference;
        name = 'separable-multiple-sampling-axes-eval';
    else
        action = @() separable.diff(points,[1,1]); expected = derivative;
        name = 'separable-multiple-sampling-axes-mixed-derivative';
    end
    actual = action(); error = max(abs(actual(:)-expected(:)));
    assert(isequal(size(actual),[4,numel(x)*numel(y)]) && error<5e-14, ...
        'mdemat:benchmark:CartesianOracle', 'Cartesian factors or flattened sample ordering disagree with the affine oracle.');
    names{end+1} = name; actions{end+1} = action; %#ok<AGROW>
    inputs{end+1} = struct('FactorBatchShapes',{{size(x),size(y)}}, ...
        'PointCounts',[numel(x),numel(y)],'OutputShape',size(actual), ...
        'DenseDoubleOutputBytes',8*numel(actual),'DeclaredOutputBudgetBytes',16*1024^2); %#ok<AGROW>
    validations{end+1} = struct('MaximumAbsoluteError',error, ...
        'Oracle','Independent affine factor values/derivatives and native kron; last factor sample varies fastest.'); %#ok<AGROW>
    scopes{end+1} = 'Retained factor representations and real three-dimensional sampling batches; complete public evaluation including budget/shape validation, factor evaluation and Cartesian output. Setup and oracle excluded.'; %#ok<AGROW>
end

space = mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],16), ...
    mdemat.common.fem.orthotopeExpansion(1,1));
callback = @() solveUwdg(space);
figuresBefore = numel(findall(groot,'Type','figure'));
result = callback();
reference = space.fit(1); error = norm(result.Dofs-reference,Inf);
assert(error<2e-12 && result.Completed && result.Steps==10 && result.Time==10/256, ...
    'mdemat:benchmark:AdvectionOracle', 'Periodic constant advection was not preserved at ten accepted steps.');
assert(numel(findall(groot,'Type','figure'))==figuresBefore, ...
    'mdemat:benchmark:UnexpectedGraphics','The silent numerical solve created a figure.');
names{end+1} = 'uwdg-physical-owner-complete-solve'; actions{end+1} = callback;
inputs{end+1} = struct('Dimension',1,'Cells',16,'PolynomialDegree',1, ...
    'GlobalDofs',space.NGlobalDofs,'StepSize',1/256,'FinalTime',10/256, ...
    'Method','Forward Euler','InitialField',1,'AdvectionVelocity',1,'Boundary','periodic');
validations{end+1} = struct('ConstantSolutionError',error,'AcceptedSteps',result.Steps, ...
    'AcceptedTime',result.Time,'Completed',result.Completed,'NewFigures',0);
scopes{end+1} = ['One fresh actual UWDG Scheme, mutable State and full numerical computation: ' ...
    'configuration, initialization/assembly, ten accepted FE steps, finalization and Scheme deletion. ' ...
    'Grid/space preparation excluded. No callbacks, telemetry, figures or output files. ' ...
    'The stationary constant trajectory exercises the same owner lifecycle and public time-method access, ' ...
    'but does not predict throughput for arbitrary advection fields.'];

% Warm every action before measurement, then alternate order between samples.
for index = 1:numel(actions), warm = actions{index}(); end %#ok<NASGU>
seconds = zeros(options.repeats,numel(actions)); measurementOrder = seconds;
for sample = 1:options.repeats
    order = 1:numel(actions);
    if mod(sample,2)==0, order = fliplr(order); end
    measurementOrder(sample,:) = order;
    for index = order, seconds(sample,index) = timeit(actions{index},1); end
end
cases = repmat(struct('Name','','Input',struct(),'Validation',struct(), ...
    'RawSeconds',[],'MedianSeconds',[],'TimingScope','','Profile',struct()),1,numel(actions));
for index = 1:numel(actions)
    cases(index) = struct('Name',names{index},'Input',inputs{index}, ...
        'Validation',validations{index},'RawSeconds',seconds(:,index).', ...
        'MedianSeconds',median(seconds(:,index)), ...
        'TimingScope',scopes{index},'Profile',profileAction(actions{index}));
end
report = struct('Schema','MdeMat.ownerBoundaryBenchmark','Version',1,'Completed',true, ...
    'MATLAB',version,'Release',version('-release'),'Computer',computer, ...
    'GeneratedAt',char(datetime('now',TimeZone='UTC',Format="yyyy-MM-dd'T'HH:mm:ss'Z'")), ...
    'WorkingDirectory',pwd,'SourceEntries',{entries},'SourcePaths',{paths}, ...
    'SourceIdentity',sourceIdentity(toolboxRoot),'Repeats',options.repeats, ...
    'MeasurementOrder',measurementOrder,'Cases',cases, ...
    'MemoryMeasured',false,'TimingAssertion',false, ...
    'Limits',['Output payload sizes are arithmetic double-array models, not allocator peak measurements. ' ...
    'TIMEIT comparisons require identical helper/workload, separate fresh MATLAB processes, ' ...
    'the same machine and correct source identities. Profiler timings include instrumentation ' ...
    'and must not be used for speed ratios. No overall or programming-paradigm speedup is asserted.']);
if strlength(options.outputFile)>0, writeBuildEvidence(options.outputFile,report); end
end

function value = solveUwdg(space)
scheme = mdemat.application.hyperbolic.UwdgScheme(config=struct( ...
    'advection',1,'ic',1,'dt',1/256,'cfl',[],'tFinal',10/256,'tOdeIntName','fe'));
guard = onCleanup(@()delete(scheme)); %#ok<NASGU>
state = mdemat.custom.execution.SpatialState(space);
result = mdemat.custom.execution.compute(scheme,state);
value = struct('Dofs',state.Dofs.U,'Time',scheme.TDisc.Time.Now, ...
    'Steps',result.execution.steps,'Completed',result.execution.completed);
end

function record = profileAction(action)
profile clear
profile on
guard = onCleanup(@()profile('off'));
value = action(); %#ok<NASGU>
profile off
data = profile('info'); functions = data.FunctionTable;
[~,order] = sort([functions.TotalTime],'descend');
top = order(1:min(25,numel(order)));
selected = find(contains(string({functions.FunctionName}), ...
    ["Vertices","SeparableFunction","UwdgScheme","OdeScheme","Scheme.get", ...
    "requireConstruction","completeConstruction","evolveScheme","captureWorkspace"]));
rows = @(indices) profileRows(functions(indices));
record = struct('FunctionCount',numel(functions),'TopFunctions',rows(top), ...
    'OwnerFunctions',rows(selected),'UseForSpeedRatio',false, ...
    'Scope','One one-output call after timeit. Bounded top 25 and selected owner call counts; instrumentation enabled, allocator tracing disabled.');
clear guard
end

function records = profileRows(functions)
records = repmat(struct('Function','','File','','Calls',0,'InstrumentedSeconds',0),1,numel(functions));
for index = 1:numel(functions)
    records(index) = struct('Function',functions(index).FunctionName, ...
        'File',functions(index).FileName,'Calls',functions(index).NumCalls, ...
        'InstrumentedSeconds',functions(index).TotalTime);
end
end

function identity = sourceIdentity(toolboxRoot)
files = dir(fullfile(toolboxRoot,'**','*')); files = files(~[files.isdir]);
records = repmat(struct('Path','','SHA256',''),1,numel(files)+1);
for index = 1:numel(files)
    file = fullfile(files(index).folder,files(index).name);
    records(index) = struct('Path',strrep(file(numel(toolboxRoot)+2:end),'\','/'), ...
        'SHA256',fileDigest(file));
end
records(end) = struct('Path','benchmarkOwnerBoundaries.m', ...
    'SHA256',fileDigest([mfilename('fullpath'),'.m']));
[~,order] = sort(string({records.Path})); records = records(order);
identity = struct('Version',1,'Algorithm','SHA-256','Files',records, ...
    'Fingerprint',digest(unicode2native(jsonencode(records),'UTF-8')), ...
    'Scope','All active toolbox payload files and the identical standalone benchmark helper; generated output excluded.');
end

function value = fileDigest(file)
stream = fopen(file,'rb');
assert(stream>=0,'mdemat:benchmark:SourceRead','Cannot hash %s.',file);
guard = onCleanup(@()fclose(stream)); %#ok<NASGU>
value = digest(fread(stream,Inf,'*uint8'));
end

function value = digest(bytes)
algorithm = java.security.MessageDigest.getInstance('SHA-256');
algorithm.update(typecast(uint8(bytes(:)),'int8'));
value = lower(reshape(dec2hex(typecast(algorithm.digest(),'uint8'),2).',1,[]));
end
