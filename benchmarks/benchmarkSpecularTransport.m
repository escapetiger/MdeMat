function report=benchmarkSpecularTransport(options)
%BENCHMARKSPECULARTRANSPORT Complete joint assembly after many reflections.
% Compare a short displacement with the same unfolded displacement after
% 2^30 common reflection periods. Every timed call discovers the overlaps,
% tabulates actual physical bases, solves cell masses and assembles sparse.
% Setup and independent invariants are excluded equally. Logical sparse
% output bytes are not MATLAB allocator or process peak memory.
arguments
    options.repeats (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.repeats,3)} = 3
    options.outputFile (1,1) string = ""
end
resolutions={512,[8,6],[3,2,2]};degrees=[2,1,1];cases=cell(1,3);
for item=1:3
    n=resolutions{item};d=numel(n);axes=cell(1,d);nv=2^d;V=zeros(d,nv);
    for a=1:d
        axes{a}=((0:n(a))/n(a)).^(1+.2*a);
        V(a,:)=a*(1-2*mod(floor((0:nv-1)/2^(a-1)),2));
    end
    space=mdemat.common.fem.Space(mdemat.data.mesh.Grid(axes), ...
        mdemat.common.fem.orthotopeExpansion(d,degrees(item)));
    sl=mdemat.custom.sldg.SemiLagrangianAssembly(space,'reflecting');
    upwind=mdemat.custom.dg.UpwindAssembly(space,'reflecting');
    short=.125;long=2*2^30+short;
    a=@()sl.assembleMatrix(V,short,0);b=@()sl.assembleMatrix(V,long,0);g=@()upwind.assembleMatrix(V);
    T=a();longT=b();A=g();difference=norm(T-longT,Inf);
    one=repmat(space.fit(1),nv,1);ell=repmat(space.integrationWeights()/nv,nv,1);
    constant=norm(T*one-one,Inf);mass=norm(ell.'*T-ell.',Inf);
    generator=max(norm(A*one,Inf),norm(ell.'*A,Inf));
    assert(max([difference,constant,mass,generator])<8e-10, ...
        'mdemat:benchmark:SpecularOracle','Joint transfer or wall generator failed its physical invariants.');
    seconds=zeros(options.repeats,3);
    for k=1:options.repeats
        if mod(k,2)
            seconds(k,1)=timeit(a,1);seconds(k,2)=timeit(b,1);
        else
            seconds(k,2)=timeit(b,1);seconds(k,1)=timeit(a,1);
        end
        seconds(k,3)=timeit(g,1);
    end
    transferStorage=whos('T');generatorStorage=whos('A');
    cases{item}=struct('Dimensions',d,'Resolution',n,'Cells',space.NMeshElements, ...
        'Degree',degrees(item),'Velocities',V,'VelocityCount',nv, ...
        'ShortInterval',short,'LongInterval',long,'ExtraCommonPeriods',2^30, ...
        'ShortRawSeconds',seconds(:,1).','LongRawSeconds',seconds(:,2).', ...
        'UpwindRawSeconds',seconds(:,3).','ShortMedianSeconds',median(seconds(:,1)), ...
        'LongMedianSeconds',median(seconds(:,2)),'UpwindMedianSeconds',median(seconds(:,3)), ...
        'EquivalentDisplacementErrorInf',difference,'ConstantErrorInf',constant, ...
        'PhysicalMassErrorInf',mass,'UpwindGeneratorErrorInf',generator, ...
        'LogicalTransferBytes',transferStorage.bytes,'LogicalUpwindBytes',generatorStorage.bytes, ...
        'TransferNonzeros',nnz(T),'GeneratorNonzeros',nnz(A));
end
report=struct('Schema','MdeMat.specularTransportBenchmark','Version',1,'Completed',true, ...
    'Release',version('-release'),'MATLAB',version,'Computer',computer,'Repeats',options.repeats, ...
    'Cases',[cases{:}],'SourceIdentity',sourceIdentity(),'PeakMemoryMeasured',false, ...
    'Scope','Prepared complete public matrix assembly; long intervals have the same exact dyadic unfolded displacement, with no event-by-event wall tracing.', ...
    'Limits','Different interval lengths, identical mathematical workload. Not a comparison against another reflection algorithm. Setup, diagnostics, plotting and export are outside timing; output bytes are not peak memory.');
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
end

function records=sourceIdentity()
entry=which('mdemat.custom.sldg.SemiLagrangianAssembly');
files={entry,fullfile(fileparts(entry),'private','cartesianTransfer.m'), ...
    which('mdemat.common.geometry.reflectionPartners'),which('mdemat.custom.dg.UpwindAssembly'), ...
    fullfile(fileparts(which('mdemat.custom.dg.UpwindAssembly')),'private','reflectingBoundaryMatrix.m'), ...
    [mfilename('fullpath'),'.m']};
records=repmat(struct('Path','','SHA256',''),1,numel(files));
for k=1:numel(files)
    stream=fopen(files{k},'rb');assert(stream>=0,'mdemat:benchmark:SourceRead','Cannot hash source.');
    guard=onCleanup(@()fclose(stream));bytes=fread(stream,Inf,'*uint8');
    digest=java.security.MessageDigest.getInstance('SHA-256');
    if ~isempty(bytes),digest.update(typecast(bytes,'int8'));end
    records(k)=struct('Path',files{k},'SHA256',lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2).',1,[])));
    clear guard
end
end
