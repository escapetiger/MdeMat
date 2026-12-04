function report=benchmarkTransportAssembly(options)
%BENCHMARKTRANSPORTASSEMBLY Complete conservative transfer/boundary assembly.
% Run this identical helper against isolated baseline/current source trees.
% Source geometry and owner construction are prepared; every timed call
% includes its own broad-phase preparation, intersections and public stages.
arguments
    options.repeats (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.repeats,3)} = 3
    options.outputFile (1,1) string = ""
end
items=cell(1,5);entry=which('mdemat.custom.sldg.SemiLagrangianAssembly');
for c=1:3
    if c<3
        cells=[129,4096];count=cells(c);axes={axisNodes(count)};delta=.013;
        type="interval";expected=intervalOverlap(axes{1},delta);
    else
        axes={axisNodes(13),axisNodes(10)};delta=[.031;-.047];type="quadrilateral";
        expected=kron(intervalOverlap(axes{2},delta(2)),intervalOverlap(axes{1},delta(1)));
    end
    space=mdemat.common.fem.Space(mdemat.data.mesh.Grid(axes),mdemat.common.fem.modalElement(type,0));
    assembly=mdemat.custom.sldg.SemiLagrangianAssembly(space,'periodic');
    action=@()assembly.assembleMatrix(delta,1,0);actual=action();
    error=norm(actual-expected,Inf);assert(error<3e-11,'mdemat:benchmark:OverlapOracle', ...
        'Conservative transfer differs from independent interval intersection lengths.');
    [raw,profile]=measure(action,options.repeats);
    [row,column,values]=find(actual);
    output=struct('Rows',row,'Columns',column,'Values',values,'Shape',size(actual));
    items{c}=result(sprintf('SLDG-%dd-%dcells',space.NDims,space.NMeshElements), ...
        struct('Dimensions',space.NDims,'Cells',space.NMeshElements,'LocalDofs',1,'Displacement',delta), ...
        raw,error,actual,profile,output);
end
for d=[2,3]
    resolution=32*ones(1,d);if d==3,resolution=8*ones(1,d);end
    space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform(repmat([0,1],1,d),resolution), ...
        mdemat.common.fem.orthotopeExpansion(d,2));
    assembly=mdemat.custom.dg.AdjointAssembly(space,'dirichlet',{'','central';'central',''});
    action=@()assembly.assembleBoundaryPair(eye(d),@boundary);
    actual=action();expected=boundaryOracle(space);
    error=0;
    for j=1:d,error=max(error,norm(actual{2,1}{j}-expected{j},Inf));end
    assert(error<2e-10,'mdemat:benchmark:BoundaryOracle', ...
        'Boundary assembly differs from independent cellwise physical moments.');
    [raw,profile]=measure(action,options.repeats);
    items{d+2}=result(sprintf('DG-boundary-%dd',d), ...
        struct('Dimensions',d,'Cells',space.NMeshElements,'LocalDofs',space.NLocalDofs,'Fields',2), ...
        raw,error,actual,profile,struct('Fingerprint',fingerprint(actual)));
end
report=struct('Schema','MdeMat.transportAssemblyBenchmark','Version',1,'Completed',true, ...
    'Release',version('-release'),'MATLAB',version,'Computer',computer,'SourceEntry',entry, ...
    'SourceIdentity',sourceFiles(entry), ...
    'Repeats',options.repeats,'Cases',[items{:}], ...
    'MemoryMeasured',false, ...
    'Scope','Prepared public assembly methods, including all actual geometric/basis/boundary stages; no original test is replaced.', ...
    'Limits','Source/mesh setup and independent oracles excluded. whos payload is logical output storage, not allocator/process peak. Instrumented profiles cannot be used for speed ratios.');
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
end

function item=result(name,input,raw,error,value,profile,output)
item=struct('Name',name,'Input',input,'RawSeconds',raw,'MedianSeconds',median(raw), ...
    'OracleErrorInf',error,'OutputFingerprint',fingerprint(value), ...
    'LogicalOutputBytes',payloadBytes(value),'Output',output,'Profile',profile);
end

function [raw,record]=measure(action,repeats)
raw=zeros(1,repeats);
for k=1:repeats,raw(k)=timeit(action,1);end
profile clear;profile on;guard=onCleanup(@()profile('off'));value=action(); %#ok<NASGU>
profile off;data=profile('info');clear guard
table=data.FunctionTable;[~,order]=sort([table.TotalTime],'descend');top=order(1:min(25,numel(order)));
selected=find(contains(string({table.FunctionName}), ...
    ["buildAabbIndex","aabbCandidates","polytopeTransfer","assembleConstantBoundaryFluxVector","solveMoments"]));
record=struct('TopFunctions',profileRows(table(top)),'TransportFunctions',profileRows(table(selected)), ...
    'UseForSpeedRatio',false);
end

function records=profileRows(table)
records=repmat(struct('Function','','File','','Calls',0,'InstrumentedSeconds',0),1,numel(table));
for k=1:numel(table)
    records(k)=struct('Function',table(k).FunctionName,'File',table(k).FileName, ...
        'Calls',table(k).NumCalls,'InstrumentedSeconds',table(k).TotalTime);
end
end

function x=axisNodes(count)
x=(0:count)/count;x(2:end-1)=x(2:end-1)+.1/count*sin(1:count-1);
end

function T=intervalOverlap(x,delta)
% Two-pointer overlap of sorted intervals: O(N) oracle storage and work.
n=numel(x)-1;length=x(end)-x(1);delta=mod(delta,length);
if delta>length/2,delta=delta-length;end
rows=zeros(6*n,1);columns=rows;values=rows;used=0;
for image=-1:1
    shift=delta+image*length;i=1;j=1;
    while i<=n&&j<=n
        a=x(i);b=x(i+1);c=x(j)+shift;d=x(j+1)+shift;
        overlap=min(b,d)-max(a,c);
        if overlap>0
            used=used+1;rows(used)=i;columns(used)=j;values(used)=overlap/(b-a);
        end
        if b<d,i=i+1;elseif d<b,j=j+1;else,i=i+1;j=j+1;end
    end
end
T=sparse(rows(1:used),columns(1:used),values(1:used),n,n);
end

function values=boundary(X)
values=[1+sum(X,1);(.2+.7i)*(1+X(1,:))];
end

function result=boundaryOracle(space)
d=space.NDims;nl=space.NLocalDofs;result=repmat({zeros(space.NGlobalDofs,2)},1,d);
for face=1:space.Element.NFluxes
    elements=space.Mesh.getBoundaryElements(face);rule=space.Element.Flux(face);
    coordinates=reshape(space.Mesh.collocate(rule.Nodes,elements),d,[]);
    moments=(conj(rule.Values).*rule.Weights)*reshape(boundary(coordinates).',rule.NPoints,[]);
    coefficients=reshape(space.Element.Mass\moments,nl,numel(elements),2);
    normals=space.Mesh.computeOutwardNormals(elements,face);
    ratios=reshape(space.Mesh.computeFaceScalingFactors(elements,face),1,[]);
    for k=1:numel(elements)
        ids=space.dofIndices(elements(k));normal=normals(:,min(k,size(normals,2)));
        ratio=ratios(min(k,numel(ratios)));
        for direction=1:d
            result{direction}(ids,:)=result{direction}(ids,:)+ ...
                reshape(coefficients(:,k,:),nl,2)*(ratio*normal(direction));
        end
    end
end
end

function bytes=payloadBytes(value)
if iscell(value)
    bytes=sum(cellfun(@payloadBytes,value),'all');
else
    info=whos('value');bytes=info.bytes;
end
end

function hash=fingerprint(value)
md=java.security.MessageDigest.getInstance('SHA-256');append(value);
hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
    function append(item)
        push(unicode2native(class(item),'UTF-8'));
        push(typecast(double(size(item)),'uint8'));
        if iscell(item)
            for index=1:numel(item),append(item{index});end
        else
            push(uint8([issparse(item),isreal(item)]));
            if issparse(item)
                [row,column,entries]=find(item);
                push(typecast(full(row(:)),'uint8'));push(typecast(full(column(:)),'uint8'));
            else,entries=item;end
            push(typecast(full(real(entries(:))),'uint8'));
            if ~isreal(entries),push(typecast(full(imag(entries(:))),'uint8'));end
        end
    end
    function push(bytes)
        % A zero sparse block has empty find outputs. Feeding zero bytes is
        % a digest no-op; avoid MATLAB/Java's ambiguous scalar-byte overload
        % for an empty numeric array, rather than hashing a fabricated value.
        bytes=uint8(full(bytes(:)));
        if ~isempty(bytes),md.update(typecast(bytes,'int8'));end
    end
end

function records=sourceFiles(entry)
folder=fileparts(entry);files={entry,which('mdemat.custom.dg.AdjointAssembly'), ...
    fullfile(folder,'private','polytopeTransfer.m'), ...
    fullfile(folder,'private','buildAabbIndex.m'),fullfile(folder,'private','aabbCandidates.m'), ...
    which('mdemat.common.fem.Space'),which('mdemat.common.fem.Element'),[mfilename('fullpath'),'.m']};
records=repmat(struct('Path','','Present',false,'SHA256',''),1,numel(files));
for k=1:numel(files)
    records(k).Path=files{k};records(k).Present=isfile(files{k});
    if ~records(k).Present,continue;end
    stream=fopen(files{k},'rb');assert(stream>=0,'mdemat:benchmark:SourceRead','Cannot hash assembly source.');
    guard=onCleanup(@()fclose(stream));md=java.security.MessageDigest.getInstance('SHA-256');
    bytes=fread(stream,Inf,'*uint8');
    if ~isempty(bytes),md.update(typecast(bytes,'int8'));end
    clear guard
    records(k).SHA256=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
end
