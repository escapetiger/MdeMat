function report=benchmarkSamplingCoordinates(options)
%BENCHMARKSAMPLINGCOORDINATES Complete original and batched physical mappings.
%   Every coordinate is checked exactly before measuring. OriginalCellLoop
%   is the original helper formula through each actual cellGeometry stage;
%   CurrentHelper calls the production helper without bypassing validation.
%   PublicPlanValidation includes its complete mutable-record validation.
%   Three fixed full calls are retained, avoiding long automatic repetitions
%   of the original thousands-of-cells geometry construction.
arguments
    options.repeats (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.repeats,3)} = 3
    options.outputFile (1,1) string = ""
end
cases=struct([]);names=["OriginalCellLoop","CurrentHelper","PublicPlanValidation"];
for d=[2,3]
    if d==2,bounds=[-.5,1.5,-1,2];resolution=[64,64];
    else,bounds=[-1,1,0,2,-.5,1.5];resolution=[12,12,8];end
    space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform(bounds,resolution), ...
        mdemat.common.fem.orthotopeExpansion(d,1,pattern="P"));
    plan=mdemat.common.fem.interiorSamplingPlan(space,4,closedCells=true);
    nodes=plan.Nodes;elements=plan.Elements;
    expected=scalarCoordinates(space,nodes,elements);
    actual=mdemat.common.fem.internal.samplingCoordinates(space,nodes,elements);
    assert(isequal(actual,expected)&&isequal(plan.Coordinates,expected), ...
        'mdemat:benchmark:SamplingCoordinates','The physical mapping changed an original coordinate.');
    validated=mdemat.common.fem.internal.validateSamplingPlan(space,plan);
    assert(isequal(validated,elements),'mdemat:benchmark:SamplingSelection','Validation changed selected-cell order.');
    callbacks={@()scalarCoordinates(space,nodes,elements), ...
        @()mdemat.common.fem.internal.samplingCoordinates(space,nodes,elements), ...
        @()mdemat.common.fem.internal.validateSamplingPlan(space,plan)};
    for k=1:numel(callbacks),callbacks{k}();end
    raw=zeros(options.repeats,numel(callbacks));
    for repetition=1:options.repeats
        order=1+mod((0:numel(callbacks)-1)+repetition-1,numel(callbacks));
        for k=order
            timer=tic;value=callbacks{k}();raw(repetition,k)=toc(timer);
            if k<3
                assert(isequal(value,expected),'mdemat:benchmark:SamplingCoordinates','A timed call changed physical coordinates.');
            else
                assert(isequal(value,elements),'mdemat:benchmark:SamplingSelection','A timed call changed selected cells.');
            end
        end
    end
    entry=struct('Dimensions',d,'Resolution',resolution,'Cells',space.NMeshElements, ...
        'ReferencePointsPerCell',size(nodes,2),'PhysicalPoints',size(actual,2), ...
        'Names',names,'RawSeconds',raw,'MedianSeconds',median(raw,1), ...
        'CoordinatesExactlyEqual',true,'CoordinateShape',size(actual), ...
        'CoordinateSHA256',numericDigest(actual),'ExtraArrayWorkspaceModelBytes',8*1024^2);
    if isempty(cases),cases=entry;else,cases(end+1)=entry;end %#ok<AGROW>
end
files={which('mdemat.common.fem.internal.samplingCoordinates'), ...
    which('mdemat.common.fem.Space'),which('mdemat.data.mesh.Grid'),[mfilename('fullpath'),'.m']};
identities=cell(size(files));
for k=1:numel(files)
    file=files{k};stream=fopen(file,'rb');assert(stream>=0,'mdemat:benchmark:SourceRead','Cannot open source.');
    guard=onCleanup(@()fclose(stream));bytes=fread(stream,Inf,'*uint8');clear guard
    identities{k}=struct('Path',file,'SHA256',byteDigest(bytes));
end
report=struct('Schema','MdeMat.samplingCoordinateBenchmark','Version',1,'Completed',true, ...
    'Release',version('-release'),'Computer',computer,'Repeats',options.repeats,'Cases',cases, ...
    'SourceIdentity',{identities},'PeakMemoryMeasured',false,'TimingAssertion',false, ...
    'Scope',"Full physical-coordinate workloads in one process with rotated timing order. OriginalCellLoop and CurrentHelper have identical inputs and exactly equal complete outputs. PublicPlanValidation is measured separately and retains all owner, rule, coordinate and optional-weight checks. Setup, exact oracles, explicit warm-up and post-timing assertions are excluded. The 8 MiB bound models additional mapping arrays, excluding the required final output and input arrays; it is not allocator or process peak memory.");
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
end

function coordinates=scalarCoordinates(space,nodes,elements)
d=space.NDims;nq=size(nodes,2);coordinates=zeros(d,nq,numel(elements));
for k=1:numel(elements)
    geometry=space.cellGeometry(elements(k));
    coordinates(:,:,k)=geometry.Origin+geometry.Jacobian*nodes;
end
coordinates=reshape(coordinates,d,[]);
end

function value=numericDigest(array)
value=byteDigest(typecast(array(:),'uint8'));
end

function value=byteDigest(bytes)
algorithm=java.security.MessageDigest.getInstance('SHA-256');
algorithm.update(typecast(bytes(:),'int8'));
value=lower(reshape(dec2hex(typecast(algorithm.digest(),'uint8'),2).',1,[]));
end
