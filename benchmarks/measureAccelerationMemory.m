function report=measureAccelerationMemory(options)
%MEASUREACCELERATIONMEMORY One operation's native Windows process high water.
% Run once in a FRESH MATLAB process for each source/backend combination:
%   measureAccelerationMemory(workload="grid",backend="baseline")
%   measureAccelerationMemory(workload="stencil",backend="matlab")
%   measureAccelerationMemory(workload="stencil",backend="native")
% Defaults are a 1e7-cell affine Grid, or 1e6 stencil rows/eight complex RHS.
% backend="baseline" calls the original applyStencil API without backend=,
% so this same helper can be copied into the original production source tree.
% Grid always executes its public MATLAB factory and computeMeasure.
%
% The process lifetime PeakWorkingSet64 cannot be reset here. Before and
% After are sampled around ONLY the public operation, after small warm-up,
% .NET initialization and large-input construction. The oracle, source hash
% and JSON work run AFTER After has been frozen. These are real OS process
% counters, not exclusive allocations or a peak of the MATLAB allocator.
arguments
    options.workload (1,1) string {mustBeMember(options.workload,["grid","stencil"])} = "stencil"
    options.backend (1,1) string {mustBeMember(options.backend,["baseline","matlab","native"])} = "matlab"
    options.axisCells (1,1) double {mustBeInteger,mustBeFinite,mustBePositive,mustBeLessThanOrEqual(options.axisCells,1e7)} = 1e7
    options.nodes (1,1) double {mustBeInteger,mustBeFinite,mustBeGreaterThanOrEqual(options.nodes,3)} = 1e6
    options.fields (1,1) double {mustBeInteger,mustBeFinite,mustBePositive} = 8
    options.maxBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 2^30
    options.outputFile (1,1) string = ""
end
report=struct('Schema','MdeMat.accelerationProcessMemory','SchemaVersion',1, ...
    'ToolboxVersion','1.0.0','Available',false,'Completed',false,'Reason','', ...
    'Release',version('-release'),'Computer',computer,'Workload',options.workload, ...
    'RequestedBackend',options.backend,'Process','Current native MATLAB process', ...
    'FreshProcessRequired',true,'Counters','Windows System.Diagnostics.Process', ...
    'Before',emptySnapshot(),'After',emptySnapshot(), ...
    'AbsolutePeakWorkingSetBytes',NaN,'BeforeHighWaterBytes',NaN, ...
    'PeakWorkingSetIncreaseBytes',NaN,'WorkingSetChangeBytes',NaN, ...
    'PrivateMemoryChangeBytes',NaN,'PeakCounterMonotone',false, ...
    'OperationSeconds',NaN,'NumericalValidation',struct(), ...
    'ExclusiveAllocatorPeakMeasured',false, ...
    'Scope',['OS process lifetime high-water counters sampled immediately before/after one public operation. ' ...
    'Their difference can be zero when startup/input construction already set a higher peak. ' ...
    'They include MATLAB/.NET/runtime sampling activity and are not operation-exclusive allocator peaks. ' ...
    'Subsequent oracle/hash/JSON allocations do not alter these frozen snapshots.']);
[process,reason]=currentProcess();
if isempty(process)
    report.Reason=reason;report.SourceIdentity=sourceIdentity(options.workload);
    writeReport(options.outputFile,report);return
end
processGuard=onCleanup(@()process.Dispose()); %#ok<NASGU>
initial=snapshot(process); % Initialize .NET counter access before any input.
if ~initial.Available
    report.Reason=initial.Reason;report.SourceIdentity=sourceIdentity(options.workload);
    writeReport(options.outputFile,report);return
end

if options.workload=="grid"
    warm=mdemat.data.mesh.Grid.uniform([0,1],16);warm.computeMeasure();clear warm
    bounds=[0,1];count=options.axisCells;
    report.Input=struct('Bounds',bounds,'AxisCells',count,'RequiredInputBytes',24);
    report.EffectiveBackend='Public Grid.uniform and computeMeasure';
    report.Operation='Complete affine Grid factory followed by computeMeasure';
    before=snapshot(process);started=tic;
    mesh=mdemat.data.mesh.Grid.uniform(bounds,count);
    value=mesh.computeMeasure();
    elapsed=toc(started);after=snapshot(process);
    % All independent checks below occur after the recorded OS counters.
    expected=1/count;measureError=abs(value-expected);
    ids=unique([1,ceil(count/2),count]);
    reference=[-.5,0,.5];actual=reshape(mesh.collocate(reference,ids),3,[]);
    literal=(reshape(ids,1,[])-1+reshape([0,.5,1],[],1))/count;
    coordinateError=max(abs(actual-literal),[],'all');
    assert(measureError<=2*eps(expected)&&coordinateError<=8*eps&& ...
        mesh.NElements==count&&mesh.NVertices==count+1, ...
        'mdemat:benchmark:GridMemoryOracle','The full factory/measure changed affine grid geometry.');
    validation=struct('Passed',true,'ActualMeasure',value,'ExpectedMeasure',expected, ...
        'MeasureAbsoluteError',measureError,'SampleCells',ids, ...
        'CoordinateMaximumAbsoluteError',coordinateError,'NElements',mesh.NElements, ...
        'NVertices',mesh.NVertices,'OracleExecutedAfterMemorySnapshot',true);
else
    small=threePointStencil(64);warmInput=complexInputs(64,2);
    warm=apply(small,warmInput,options.backend,options.maxBytes);
    assert(isequal(size(warm),[64,2])&&all(isfinite(warm),'all'), ...
        'mdemat:benchmark:Warmup','The requested stencil backend did not complete its warm-up.');
    clear small warmInput warm
    n=options.nodes;q=options.fields;
    stencil=threePointStencil(n);
    U=complexInputs(n,q);
    report.Input=struct('Rows',n,'Fields',q,'NumericClass','complex double', ...
        'RequiredRhsBytes',16*n*q,'StencilEntries',3*n,'MaxBytes',options.maxBytes, ...
        'Generation','complex(sin(row/13+field/11),cos(row/17+field/7)), filled by columns in bounded row blocks');
    if options.backend=="baseline",report.EffectiveBackend='Original public API default, no backend argument';
    else,report.EffectiveBackend=options.backend;end
    report.Operation='One complete public applyStencil including validation and output allocation';
    before=snapshot(process);started=tic;
    V=apply(stencil,U,options.backend,options.maxBytes);
    elapsed=toc(started);after=snapshot(process);
    % The independent neighboring-value oracle is intentionally delayed.
    validation=stencilOracle(U,V);
end
report.Before=before;report.After=after;report.OperationSeconds=elapsed;
report.NumericalValidation=validation;report.Completed=true;
report.Available=before.Available&&after.Available;
if report.Available
    report.AbsolutePeakWorkingSetBytes=after.PeakWorkingSet64;
    report.BeforeHighWaterBytes=before.PeakWorkingSet64;
    report.PeakWorkingSetIncreaseBytes=after.PeakWorkingSet64-before.PeakWorkingSet64;
    report.WorkingSetChangeBytes=after.WorkingSet64-before.WorkingSet64;
    report.PrivateMemoryChangeBytes=after.PrivateMemorySize64-before.PrivateMemorySize64;
    report.PeakCounterMonotone=after.PeakWorkingSet64>=before.PeakWorkingSet64;
else
    report.Reason=strjoin({before.Reason,after.Reason},' | ');
end
report.CapturedUTC=char(datetime('now',TimeZone='UTC',Format="yyyy-MM-dd'T'HH:mm:ss.SSS'Z'"));
report.SourceIdentity=sourceIdentity(options.workload);
report.NativeIdentity=nativeIdentity();
writeReport(options.outputFile,report);
end

function [process,reason]=currentProcess()
process=[];reason='';
if ~ispc
    reason='Windows .NET process counters are unavailable on this platform.';return
end
try
    process=System.Diagnostics.Process.GetProcessById(int32(feature('getpid')));
catch first
    try
        NET.addAssembly('System');
        process=System.Diagnostics.Process.GetProcessById(int32(feature('getpid')));
    catch second
        reason=sprintf('%s: %s | %s: %s',first.identifier,first.message,second.identifier,second.message);
    end
end
end

function value=emptySnapshot()
value=struct('Available',false,'ProcessId',NaN,'WorkingSet64',NaN, ...
    'PeakWorkingSet64',NaN,'PrivateMemorySize64',NaN,'Units','bytes','Reason','');
end

function value=snapshot(process)
value=emptySnapshot();
try
    process.Refresh();
    value.ProcessId=double(process.Id);
    value.WorkingSet64=double(process.WorkingSet64);
    value.PeakWorkingSet64=double(process.PeakWorkingSet64);
    value.PrivateMemorySize64=double(process.PrivateMemorySize64);
    value.Available=all(isfinite([value.WorkingSet64,value.PeakWorkingSet64,value.PrivateMemorySize64]));
    if ~value.Available,value.Reason='The native process returned a nonfinite memory counter.';end
catch failure
    value.Reason=sprintf('%s: %s',failure.identifier,failure.message);
end
end

function U=complexInputs(n,fields)
% No full n-by-fields real/imaginary input temporaries precede the snapshot.
U=zeros(n,fields,'like',1i);
for field=1:fields
    for first=1:65536:n
        rows=first:min(n,first+65536-1);x=reshape(rows,[],1);
        U(rows,field)=complex(sin(x/13+field/11),cos(x/17+field/7));
    end
end
end

function stencil=threePointStencil(n)
boundary=struct('RowOffsets',[1;4;7],'ColumnIds',[1;2;3;n-2;n-1;n], ...
    'Weights',[1;-2;1;1;-2;1]);
kernel=struct('InteriorRows',(2:n-1).','Offsets',[-1;0;1],'Weights',[1;-2;1], ...
    'BoundaryRows',[1;n],'Boundary',boundary);
stencil=struct('Version',1,'SourceSize',n,'TargetSize',n,'DerivativeOrder',2, ...
    'Storage',"uniform",'Kernel',kernel,'Certificate',struct('PolynomialDegree',2));
end

function V=apply(stencil,U,backend,maxBytes)
if backend=="baseline"
    V=mdemat.common.fdm.applyStencil(stencil,U,maxBytes=maxBytes);
else
    V=mdemat.common.fdm.applyStencil(stencil,U,backend=backend,maxBytes=maxBytes);
end
end

function report=stencilOracle(U,V)
n=size(U,1);fields=size(U,2);differenceNorm=0;referenceNorm=0;largest=0;
assert(isequal(size(V),size(U)),'mdemat:benchmark:StencilMemoryOracle','The stencil result has invalid axes.');
for field=1:fields
    expected=zeros(n,1,'like',U);
    expected(2:n-1)=U(1:n-2,field)-2*U(2:n-1,field)+U(3:n,field);
    expected(1)=U(1,field)-2*U(2,field)+U(3,field);
    expected(n)=U(n-2,field)-2*U(n-1,field)+U(n,field);
    delta=V(:,field)-expected;
    largest=max(largest,max(abs(delta)));
    differenceNorm=hypot(differenceNorm,norm(delta,2));
    referenceNorm=hypot(referenceNorm,norm(expected,2));
end
relative=differenceNorm/max(1,referenceNorm);
assert(all(isfinite(V),'all')&&relative<5e-14&&largest<5e-13, ...
    'mdemat:benchmark:StencilMemoryOracle','The result differs from the direct neighboring-value action.');
report=struct('Passed',true,'MaximumAbsoluteError',largest,'ErrorFrobeniusNorm',differenceNorm, ...
    'ReferenceFrobeniusNorm',referenceNorm,'RelativeFrobeniusError',relative, ...
    'OracleExecutedAfterMemorySnapshot',true);
end

function records=sourceIdentity(workload)
paths={[mfilename('fullpath'),'.m']};
if workload=="grid"
    paths=[paths,{which('mdemat.data.mesh.Grid'),which('mdemat.data.index.MultiIndexer')}];
else
    source=which('mdemat.common.fdm.applyStencil');folder=fileparts(source);
    paths=[paths,{source,fullfile(folder,'private','fdmStencilEntries.m'), ...
        fullfile(folder,'private','stencilApplyMex.c')}];
end
records=struct('Path',{},'Present',{},'SHA256',{},'Reason',{});
for k=1:numel(paths),records(k)=fileIdentity(paths{k});end
end

function record=nativeIdentity()
folder=fileparts(which('mdemat.common.fdm.applyStencil'));
record=struct('Extension',mexext,'Binary',fileIdentity(fullfile(folder,'private',['stencilApplyMex.',mexext])), ...
    'Source',fileIdentity(fullfile(folder,'private','stencilApplyMex.c')));
end

function record=fileIdentity(file)
record=struct('Path',strrep(file,'\','/'),'Present',isfile(file),'SHA256','','Reason','');
if ~record.Present,record.Reason='The file is absent in this source tree/platform.';return;end
if ~usejava('jvm'),record.Reason='SHA-256 identity is unavailable without the MATLAB JVM.';return;end
fid=fopen(file,'rb');assert(fid>=0,'mdemat:benchmark:SourceRead','Cannot read source identity.');
guard=onCleanup(@()fclose(fid));bytes=fread(fid,Inf,'*uint8');
digest=java.security.MessageDigest.getInstance('SHA-256');digest.update(typecast(bytes,'int8'));
record.SHA256=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2).',1,[]));
end

function writeReport(file,report)
if strlength(file)==0,return;end
folder=fileparts(file);if strlength(folder)>0&&~isfolder(folder),mkdir(folder);end
fid=fopen(file,'w','n','UTF-8');assert(fid>=0,'mdemat:benchmark:EvidenceWrite','Cannot write memory evidence.');
guard=onCleanup(@()fclose(fid));fprintf(fid,'%s\n',jsonencode(report,PrettyPrint=true));
end
