function report=benchmarkStencilBackends(options)
%BENCHMARKSTENCILBACKENDS Compare MATLAB/MEX/automatic actions on fixed inputs.
% Hand-written three/five-point records avoid timing or constructing large
% axisStencil weight solves. Independent sparse matrices define the oracles.
arguments
    options.repetitions (1,1) double {mustBeInteger,mustBeFinite,mustBeGreaterThanOrEqual(options.repetitions,3)} = 3
    options.outputFile (1,1) string = ""
end
folder=fileparts(which('mdemat.common.fdm.applyStencil'));
assert(exist(fullfile(folder,'private',['stencilApplyMex.',mexext]),'file')==3, ...
    'mdemat:benchmark:NativeRequired','Build the optional host kernel before this explicit native benchmark.');
settings={"uniform",1024,1,3,false,"normal"; ...
    "uniform",65536,1,3,false,"normal"; ...
    "uniform",65536,8,5,false,"normal"; ...
    "uniform",65536,8,3,true,"adjoint"; ...
    "indexed",65536,8,3,true,"normal"; ...
    "indexed",65536,8,3,true,"transpose"};
cases=cell(1,size(settings,1));
for k=1:numel(cases),cases{k}=prepareCase(settings{k,:});end
raw=zeros(options.repetitions,numel(cases),3);executionOrder=raw;
for k=1:numel(cases)
    cases{k}.MatlabAction();cases{k}.NativeAction();cases{k}.AutoAction();
end
for repetition=1:options.repetitions
    order=1:numel(cases);if mod(repetition,2)==0,order=fliplr(order);end
    for k=order
        actions={cases{k}.MatlabAction,cases{k}.NativeAction,cases{k}.AutoAction};
        backends=mod((0:2)+repetition+k-2,3)+1;
        executionOrder(repetition,k,:)=reshape(backends,1,1,3);
        for backend=backends
            raw(repetition,k,backend)=timeit(actions{backend});
        end
    end
end
records=struct('Name',{},'Inputs',{},'NumericalValidation',{},'MemoryModel',{},'Scope',{});
for k=1:numel(cases)
    records(k)=rmfield(cases{k},{'MatlabAction','NativeAction','AutoAction'});
end
report=struct('Schema','MdeMat.stencilBackendBenchmark','Version',1, ...
    'Release',version('-release'),'Computer',computer,'Passed',true, ...
    'BackendOrder',{{'matlab','native','auto'}},'Cases',records,'RawSeconds',raw, ...
    'MedianSeconds',reshape(median(raw,1),numel(cases),3),'ExecutionOrder',executionOrder, ...
    'Repetitions',options.repetitions,'PeakMemoryMeasured',false, ...
    'TimingAssertions',false,'Scope', ...
    'Complete public applyStencil, including mutable-record/range/budget validation and output allocation. Identical stored input values and operations; setup/oracles/warm-up excluded.');
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
end

function item=prepareCase(storage,n,fields,width,isComplex,operation)
[stencil,matrix,entries]=makeStencil(storage,n,width,isComplex);
U=sin((1:n).'/13+(1:fields)/11);
if isComplex,U=U+1i*cos((1:n).'/17+(1:fields)/7);end
switch operation
    case "normal",expected=matrix*U;
    case "transpose",expected=matrix.'*U;
    otherwise,expected=matrix'*U;
end
certificate=inputCertificate(stencil,U,operation);
matlabAction=@()mdemat.common.fdm.applyStencil(stencil,U,operation=operation,backend="matlab");
nativeAction=@()mdemat.common.fdm.applyStencil(stencil,U,operation=operation,backend="native");
autoAction=@()mdemat.common.fdm.applyStencil(stencil,U,operation=operation,backend="auto");
portable=matlabAction();native=nativeAction();automatic=autoAction();
scale=max(1,norm(expected,'fro'));
matlabError=norm(portable-expected,'fro')/scale;
nativeError=norm(native-expected,'fro')/scale;
autoError=norm(automatic-expected,'fro')/scale;
difference=norm(native-portable,'fro')/scale;
autoMatlabDifference=norm(automatic-portable,'fro')/scale;
autoNativeDifference=norm(automatic-native,'fro')/scale;
assert(max([matlabError,nativeError,autoError,difference,autoMatlabDifference,autoNativeDifference])<5e-14, ...
    'mdemat:benchmark:StencilOracle','A backend differs from the literal sparse operator.');
assert(strcmp(certificate,inputCertificate(stencil,U,operation)), ...
    'mdemat:benchmark:InputMutation','Backend application changed an immutable benchmark input.');
bitmap=0;if storage=="uniform",bitmap=n;end
memory=struct('ExpandedNumericCooBytes',24*entries, ...
    'NativeUniformPartitionBitmapBytes',bitmap,'OutputBytes',8*(1+isComplex)*n*fields, ...
    'PeakMeasured',false,'Scope', ...
    'Named numeric COO arrays versus native partition bitmap only. Output/input, validation masks, struct headers and native allocator/BLAS workspaces are excluded.');
item=struct('Name',sprintf('%s-%d-q%d-width%d-%s',storage,n,fields,width,operation), ...
    'Inputs',struct('Storage',storage,'SourceSize',n,'TargetSize',n,'Fields',fields, ...
    'Width',width,'Complex',isComplex,'Operation',operation,'Entries',entries,'SHA256',certificate), ...
    'NumericalValidation',struct('MatlabRelativeError',matlabError,'NativeRelativeError',nativeError, ...
    'AutoRelativeError',autoError,'RelativeBackendDifference',difference, ...
    'RelativeAutoMatlabDifference',autoMatlabDifference,'RelativeAutoNativeDifference',autoNativeDifference, ...
    'InputUnchanged',true), ...
    'MemoryModel',memory,'Scope', ...
    'Hand-written interior differential stencil with identity boundary rows; all fields and requested transpose/adjoint action are timed.', ...
    'MatlabAction',matlabAction,'NativeAction',nativeAction,'AutoAction',autoAction);
end

function [s,A,entries]=makeStencil(storage,n,width,isComplex)
radius=(width-1)/2;interior=(1+radius:n-radius).';
boundary=[(1:radius).';(n-radius+1:n).'];offsets=(-radius:radius).';
if width==3,weights=[1;-2;1];else,weights=[-1;16;-30;16;-1]/12;end
factor=1;if isComplex,factor=1+.25i;end
weights=factor*weights;
boundaryKernel=struct('RowOffsets',(1:numel(boundary)+1).', ...
    'ColumnIds',boundary,'Weights',ones(numel(boundary),1));
entries=numel(interior)*width+numel(boundary);
if storage=="uniform"
    kernel=struct('InteriorRows',interior,'Offsets',offsets,'Weights',weights, ...
        'BoundaryRows',boundary,'Boundary',boundaryKernel);
else
    % This benchmark's indexed formula is the same three-point matrix in CSR.
    assert(width==3);
    counts=[1;3*ones(n-2,1);1];
    columns=[1;reshape([interior-1,interior,interior+1].',[],1);n];
    values=[1;repmat(weights,n-2,1);1];
    kernel=struct('RowOffsets',[1;1+cumsum(counts)],'ColumnIds',columns,'Weights',values);
end
s=struct('Version',1,'SourceSize',n,'TargetSize',n,'DerivativeOrder',2, ...
    'Storage',storage,'Kernel',kernel,'Certificate', ...
    struct('InteriorPolynomialDegree',width-1,'Boundary',"identity"));
A=spdiags(repmat(weights.',n,1),offsets.',n,n);
A(boundary,:)=0;
A=A+sparse(boundary,boundary,ones(numel(boundary),1),n,n);
end

function value=inputCertificate(s,U,operation)
parts={mdemat.utils.base.hash(U),mdemat.utils.base.hash( ...
    [s.Version,s.SourceSize,s.TargetSize,s.DerivativeOrder,s.Certificate.InteriorPolynomialDegree])};
if s.Storage=="uniform"
    arrays={s.Kernel.InteriorRows,s.Kernel.Offsets,s.Kernel.Weights,s.Kernel.BoundaryRows, ...
        s.Kernel.Boundary.RowOffsets,s.Kernel.Boundary.ColumnIds,s.Kernel.Boundary.Weights};
else
    arrays={s.Kernel.RowOffsets,s.Kernel.ColumnIds,s.Kernel.Weights};
end
for k=1:numel(arrays),parts{end+1}=mdemat.utils.base.hash(arrays{k});end
value=mdemat.utils.base.hash(uint8([char(s.Storage),':',char(operation),':',strjoin(parts,'|')]));
end
