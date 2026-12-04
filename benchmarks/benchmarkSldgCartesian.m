function report=benchmarkSldgCartesian(options)
%BENCHMARKSLDGCARTESIAN Full Cartesian transfer versus retained convex oracle.
% Each timed call includes public stage dispatch, overlap discovery, physical
% basis tabulation, local mass solves and sparse assembly. Mesh/owner setup
% is excluded equally. Raw TIMEIT samples are retained; WHOS storage is the
% logical sparse output size, not process/allocator peak memory.
arguments
    options.repeats (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.repeats,3)} = 3
    options.outputFile (1,1) string = ""
end
cases={4096,0;[12,10],2;[3,2,2],1};items=cell(1,size(cases,1));
for c=1:size(cases,1)
    counts=cases{c,1};p=cases{c,2};d=numel(counts);axes=cell(1,d);
    for a=1:d
        t=(0:counts(a))/counts(a);
        axes{a}=t.^(.85+.3*a);
    end
    mesh=mdemat.data.mesh.Grid(axes);
    space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(d,p));
    current=mdemat.custom.sldg.SemiLagrangianAssembly(space,'periodic');
    reference=mdematbenchmark.SldgPolytopeReference(space,'periodic');
    velocity=(.031*(1:d).').*(-1).^(1:d).';
    runCurrent=@()current.assembleMatrix(velocity,1,0);
    runReference=@()reference.assembleMatrix(velocity,1,0);
    actual=runCurrent();expected=runReference();difference=norm(actual-expected,Inf);
    assert(difference<8e-11,'mdemat:benchmark:SldgCartesianOracle', ...
        'The Cartesian overlap differs from independent convex clipping.');
    one=space.fit(1);weights=space.integrationWeights();
    constantError=norm(actual*one-one,Inf);massError=norm(weights.'*actual-weights.',Inf);
    assert(max(constantError,massError)<8e-11,'mdemat:benchmark:SldgCartesianInvariant', ...
        'The transfer must preserve constants and physical integral.');
    % Alternate measurement order to limit systematic warm-up/order effects.
    seconds=zeros(options.repeats,2);
    for k=1:options.repeats
        if mod(k,2)
            seconds(k,1)=timeit(runCurrent,1);seconds(k,2)=timeit(runReference,1);
        else
            seconds(k,2)=timeit(runReference,1);seconds(k,1)=timeit(runCurrent,1);
        end
    end
    info=whos('actual');
    items{c}=struct('Dimensions',d,'Resolution',counts,'Cells',mesh.NElements, ...
        'Degree',p,'LocalDofs',space.NLocalDofs,'Displacement',velocity, ...
        'CartesianRawSeconds',seconds(:,1).','PolytopeRawSeconds',seconds(:,2).', ...
        'CartesianMedianSeconds',median(seconds(:,1)), ...
        'PolytopeMedianSeconds',median(seconds(:,2)), ...
        'Speedup',median(seconds(:,2))/median(seconds(:,1)), ...
        'OracleErrorInf',difference,'ConstantErrorInf',constantError, ...
        'PhysicalMassErrorInf',massError,'Nonzeros',nnz(actual), ...
        'LogicalOutputBytes',info.bytes);
end
report=struct('Schema','MdeMat.sldgCartesianBenchmark','Version',1,'Completed',true, ...
    'Release',version('-release'),'MATLAB',version,'Computer',computer, ...
    'Repeats',options.repeats,'Cases',[items{:}], ...
    'SourceIdentity',sourceIdentity(),'PeakMemoryMeasured',false, ...
    'Scope','Prepared complete public matrix assembly; both paths checked against retained convex geometry and physical invariants.', ...
    'Limits','Excludes common mesh/owner construction. Logical output storage is not process/allocator peak. No boundary-lift speedup is claimed.');
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
end

function records=sourceIdentity()
entry=which('mdemat.custom.sldg.SemiLagrangianAssembly');folder=fileparts(entry);
files={entry,fullfile(folder,'private','cartesianTransfer.m'), ...
    fullfile(folder,'private','polytopeTransfer.m'), ...
    which('mdematbenchmark.SldgPolytopeReference'),[mfilename('fullpath'),'.m']};
records=repmat(struct('Path','','Present',false,'SHA256',''),1,numel(files));
for k=1:numel(files)
    records(k).Path=files{k};records(k).Present=isfile(files{k});
    if ~records(k).Present,continue;end
    stream=fopen(files{k},'rb');assert(stream>=0,'mdemat:benchmark:SourceRead','Cannot hash source.');
    guard=onCleanup(@()fclose(stream));md=java.security.MessageDigest.getInstance('SHA-256');
    bytes=fread(stream,Inf,'*uint8');
    if ~isempty(bytes),md.update(typecast(bytes,'int8'));end
    clear guard
    records(k).SHA256=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
end
