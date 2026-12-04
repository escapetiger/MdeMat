function report = benchmarkMacroProjection(options)
%BENCHMARKMACROPROJECTION Small paired-source radiation projection workload.
%   Run the identical helper in fresh baseline/current MATLAB processes.
%   The spatial DG P1 space and velocity modal spaces are prepared outside
%   timing: two macro modes, three micro modes, four resolved angular nodes.
%   Oracles use public basis/nodes/weights and ordinary weighted Gram solves,
%   never the high-level projection API under measurement. No PDE is run.
arguments
    options.repeats (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.repeats,3),mustBeFinite} = 3
    options.outputFile (1,1) string = ""
end

entry = which('mdemat.application.radiation.MacroMicroState');
assert(~isempty(entry),'mdemat:benchmark:MissingSource','Enable exactly one MdeMat source tree.');
toolboxRoot = fileparts(fileparts(fileparts(fileparts(entry))));
grid = mdemat.data.mesh.Grid.uniform([0,1],8);
space = mdemat.common.fem.Space(grid,mdemat.common.fem.orthotopeExpansion(1,1));
macro = mdemat.common.spm.angularSpace(1,2,reduction='symmetry',np=4);
micro = mdemat.common.spm.angularSpace(1,3,reduction='symmetry',np=4);
state = mdemat.application.radiation.MacroMicroState(space, ...
    mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
state.Dofs.U = zeros(state.NXDofs,state.NVMacroDofs);
state.Dofs.G = zeros(state.NXDofs,state.NVMicroDofs);
state.Dofs.F = zeros(state.NXDofs,state.NVMicroDofs);
% Cache=[] and Status=0 are a valid neutral owner workspace in both releases.
% Baseline resets these public fields after each successful projection;
% the current release preserves them without overwriting the caller state.
state.reset();
ownerBefore = state.captureWorkspace();
field = @(X,V) (1+.1*X(1,:)).*(1+.2*V(1,:));

volume = space.Element.Volume;
referencePoints = volume.Nodes;
x = reshape(grid.collocate(referencePoints),1,[]);
left = angularData(macro); right = angularData(micro);
leftAtRight = macro.Basis.eval(right.Nodes);
assert(size(left.Basis,1)==2 && size(right.Basis,1)==3 && ...
    numel(left.Weights)==4 && numel(right.Weights)==4, ...
    'mdemat:benchmark:ResolvedAngularRule','Require exactly two/three independent modes and four angular samples.');
assert(rcond(left.Gram)>1e-12 && rcond(right.Gram)>1e-12, ...
    'mdemat:benchmark:ResolvedAngularRule','The independent weighted Gram matrices must be invertible.');

% This field is a product of two affine factors. Spatial fitting is performed
% independently cell by cell from the reference basis and integration rule.
% The constant affine cell determinant cancels from each local Gram solve.
fLeft = (1+.1*x(:))*(1+.2*left.Nodes);
fRight = (1+.1*x(:))*(1+.2*right.Nodes);
fitLeft = spatialFitOracle(space,referencePoints,volume.Weights,fLeft);
fitRight = spatialFitOracle(space,referencePoints,volume.Weights,fRight);
[fitMacro,fitMicro] = angularOracle(fitLeft,fitRight,left,right,leftAtRight);
[valueMacro,valueMicro] = angularOracle(fLeft,fRight,left,right,leftAtRight);

% The left trace has outward normal -1: positive velocities carry prescribed
% inflow, negative velocities carry the accepted internal field, here zero.
% The angular half-range makes this a nontrivial micro projection even though
% the volume affine angular field is fully represented by the macro space.
boundaryLeft = (1+.2*left.Nodes).*(left.Nodes>0);
boundaryRight = (1+.2*right.Nodes).*(right.Nodes>0);
[traceMacro,traceMicro] = angularOracle(boundaryLeft,boundaryRight,left,right,leftAtRight);
assert(norm(traceMicro,Inf)>1e-3,'mdemat:benchmark:BoundaryOracle', ...
    'The half-range inflow must exercise a nonzero micro residual.');

names = {'macroFit','microFit','macroFEval','microFEval','macroTraceEvaluate','microTraceEvaluate'};
actions = {@()state.macroFit(field),@()state.microFit(field), ...
    @()state.macroFEval(field,x=x),@()state.microFEval(field,x=x), ...
    @()state.macroTraceEvaluate(1,field),@()state.microTraceEvaluate(1,field)};
oracles = {fitMacro,fitMicro,valueMacro,valueMicro,traceMacro,traceMicro};
scopes = { ...
    'Complete public macroFit: spatial field fitting, angular moments/recovery and owned scratch lifecycle.', ...
    'Complete public microFit: spatial fitting at both angular rules, macro subtraction, micro Gram solve and scratch lifecycle.', ...
    'Complete public macroFEval at prepared physical points: field sampling, angular moments/recovery and scratch lifecycle.', ...
    'Complete public microFEval at prepared physical points: field sampling, macro subtraction, micro Gram solve and scratch lifecycle.', ...
    'Complete public macroTraceEvaluate at the left physical boundary: face plan, half-range inflow/outflow, angular moments and scratch lifecycle.', ...
    'Complete public microTraceEvaluate at the left physical boundary: face plan, half-range inflow/outflow, macro subtraction and micro Gram solve.'};
validations = cell(size(actions));
for index = 1:numel(actions)
    actual = actions{index}(); expected = oracles{index};
    difference = norm(actual-expected,Inf);
    unchanged = isequaln(state.captureWorkspace(),ownerBefore);
    assert(isequal(size(actual),size(expected)) && difference<3e-12*max(1,norm(expected,Inf)), ...
        'mdemat:benchmark:ProjectionOracle','%s disagrees with independent weighted Gram projection.',names{index});
    assert(unchanged,'mdemat:benchmark:ProjectionOwner','%s changed the neutral caller-owned numerical workspace.',names{index});
    validations{index} = struct('MaximumRowSumError',difference,'OutputShape',size(actual), ...
        'OracleNormInf',norm(expected,Inf),'OwnerWorkspaceUnchanged',unchanged);
end

raw = zeros(options.repeats,numel(actions)); measurementOrder = raw;
for sample = 1:options.repeats
    order = 1:numel(actions); if mod(sample,2)==0,order=fliplr(order);end
    measurementOrder(sample,:) = order;
    for index = order,raw(sample,index)=timeit(actions{index},1);end
end
cases = repmat(struct('Name','','RawSeconds',[],'MedianSeconds',0, ...
    'Validation',struct(),'TimingScope','','Profile',struct()),1,numel(actions));
for index = 1:numel(actions)
    cases(index) = struct('Name',names{index},'RawSeconds',raw(:,index).', ...
        'MedianSeconds',median(raw(:,index)),'Validation',validations{index}, ...
        'TimingScope',scopes{index},'Profile',profileAction(actions{index}));
end
assert(isequaln(state.captureWorkspace(),ownerBefore),'mdemat:benchmark:ProjectionOwner', ...
    'Timing/profiling changed accepted fields, cache, status, levels or summand weights.');
report = struct('Schema','MdeMat.macroProjectionBenchmark','Version',1,'Completed',true, ...
    'MATLAB',version,'Release',version('-release'),'Computer',computer, ...
    'GeneratedAt',char(datetime('now',TimeZone='UTC',Format="yyyy-MM-dd'T'HH:mm:ss'Z'")), ...
    'WorkingDirectory',pwd,'SourceEntry',entry,'SourceIdentity',sourceIdentity(toolboxRoot), ...
    'Repeats',options.repeats,'MeasurementOrder',measurementOrder,'Cases',cases, ...
    'Input',struct('Cells',8,'SpatialDegree',1,'SpatialDofs',state.NXDofs, ...
    'PhysicalSamplingPoints',numel(x),'MacroModes',2,'MicroModes',3,'AngularPoints',4, ...
    'Field','(1+0.1*x)*(1+0.2*v)','AcceptedInternalField',0,'Boundary','left half-range inflow'), ...
    'Oracle',struct('MacroGramCondition',cond(left.Gram),'MicroGramCondition',cond(right.Gram), ...
    'Formula','C=M_macro\\(conj(B_macro)*diag(w_macro)*F_macro.''); U=(M_macro*C).''; G=(M_micro\\(conj(B_micro)*diag(w_micro)*(F_micro-C.''*B_macro_at_micro).'')).''.', ...
    'SharedLowLevelMath','The oracle and implementation use the same public basis and quadrature definitions; independent ordinary dense weighted products/backslash replace high-level macro/micro/spatial projection methods.'), ...
    'OwnerWorkspaceUnchanged',true,'MemoryMeasured',false,'TimingAssertion',false, ...
    'Limits',['Fixture construction and oracle preparation excluded. First validation warms method/geometry caches before timeit. ' ...
    'Baseline reset-on-return and current preserve-on-return are compared only on their common neutral caller workspace; ' ...
    'this does not certify baseline preservation of nonempty caller caches. Copy/factor lifetime differences remain part of each complete public call. ' ...
    'No full PDE, allocator peak, language-paradigm claim or asserted speedup. Profiler times include instrumentation and cannot form speed ratios.']);
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
end

function data = angularData(space)
rule = space.Projection; nodes = rule.Nodes; weights = rule.Weights(:).';
basis = space.Basis.eval(nodes);
weighted = conj(basis).*weights;
data = struct('Nodes',nodes,'Weights',weights,'Basis',basis, ...
    'WeightedBasis',weighted,'Gram',weighted*basis.');
end

function coefficients = spatialFitOracle(space,points,weights,values)
basis = space.Element.Basis.eval(points);
weighted = conj(basis).*reshape(weights,1,[]); gram = weighted*basis.';
count = numel(weights); coefficients = zeros(space.NGlobalDofs,size(values,2));
for cellId = 1:space.NMeshElements
    samples = (cellId-1)*count+(1:count);
    coefficients(space.dofIndices(cellId),:) = gram\(weighted*values(samples,:));
end
end

function [macro,micro] = angularOracle(leftSamples,rightSamples,left,right,leftAtRight)
coefficients = left.Gram\(left.WeightedBasis*leftSamples.');
macro = (left.Gram*coefficients).';
residual = rightSamples-coefficients.'*leftAtRight;
micro = (right.Gram\(right.WeightedBasis*residual.')).';
end

function record = profileAction(action)
profile clear
profile on
guard = onCleanup(@()profile('off'));
value = action(); %#ok<NASGU>
profile off
data = profile('info'); table = data.FunctionTable;
[~,order] = sort([table.TotalTime],'descend'); top=order(1:min(25,numel(order)));
selected = find(contains(string({table.FunctionName}), ...
    ["MacroMicroState","projectionWorkspace","copyElement","solveMoments","fitSamples","factorLeastSquares"]));
record = struct('FunctionCount',numel(table),'TopFunctions',profileRows(table(top)), ...
    'ProjectionFunctions',profileRows(table(selected)),'UseForSpeedRatio',false);
clear guard
end

function rows = profileRows(table)
rows = repmat(struct('Function','','File','','Calls',0,'InstrumentedSeconds',0),1,numel(table));
for index = 1:numel(table)
    rows(index) = struct('Function',table(index).FunctionName,'File',table(index).FileName, ...
        'Calls',table(index).NumCalls,'InstrumentedSeconds',table(index).TotalTime);
end
end

function identity = sourceIdentity(toolboxRoot)
files = dir(fullfile(toolboxRoot,'**','*')); files=files(~[files.isdir]);
records = repmat(struct('Path','','SHA256',''),1,numel(files)+1);
for index = 1:numel(files)
    file=fullfile(files(index).folder,files(index).name);
    records(index)=struct('Path',strrep(file(numel(toolboxRoot)+2:end),'\','/'),'SHA256',fileDigest(file));
end
records(end)=struct('Path','benchmarkMacroProjection.m','SHA256',fileDigest([mfilename('fullpath'),'.m']));
[~,order]=sort(string({records.Path}));records=records(order);
identity=struct('Version',1,'Algorithm','SHA-256','Files',records, ...
    'Fingerprint',digest(unicode2native(jsonencode(records),'UTF-8')), ...
    'Scope','All active toolbox payload files and identical standalone benchmark helper; generated output excluded.');
end
function value = fileDigest(file)
stream=fopen(file,'rb');assert(stream>=0,'mdemat:benchmark:SourceRead','Cannot hash %s.',file);
guard=onCleanup(@()fclose(stream)); %#ok<NASGU>
value=digest(fread(stream,Inf,'*uint8'));
end
function value = digest(bytes)
algorithm=java.security.MessageDigest.getInstance('SHA-256');
algorithm.update(typecast(uint8(bytes(:)),'int8'));
value=lower(reshape(dec2hex(typecast(algorithm.digest(),'uint8'),2).',1,[]));
end
