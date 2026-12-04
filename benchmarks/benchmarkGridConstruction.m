function report = benchmarkGridConstruction(options)
%BENCHMARKGRIDCONSTRUCTION Affine creation, scale and selected public geometry.
%   Run the identical benchmark in baseline/current fresh MATLAB processes.
%   Construction is measured separately from the scalar mesh measure and a
%   fixed selected-cell collocation/Jacobian workload. Full axis expansion
%   is not a required output of any of these operations.
arguments
    options.repeats (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.repeats,3)} = 3
    options.outputFile (1,1) string = ""
end
inputs = {[-2,3],1e6; [-2,3],1e7; [-1,2,3,5,-2,2],[1e6,3,2]};
names = ["Construction","Measure","SelectedGeometry"];
cases = cell(1,size(inputs,1));
for c = 1:size(inputs,1)
    bounds = inputs{c,1}; resolution = inputs{c,2}; d = numel(resolution);
    lower = bounds(1:2:end); upper = bounds(2:2:end); h = (upper-lower)./resolution;
    factory = @()mdemat.data.mesh.Grid.uniform(bounds,resolution);
    mesh = factory();
    ids = [prod(resolution);1;prod(resolution)-1;1];
    reference = [-ones(d,1)/2,zeros(d,1),ones(d,1)/2, ...
        reshape(linspace(-.4,.4,4*d),d,4)];
    expected = affineGeometry(bounds,resolution,reference,ids);
    actual = publicGeometry(mesh,reference,ids);
    tolerance = 4*eps(max([1,abs(bounds)]));
    assert(max(abs(actual-expected))<=tolerance, ...
        'mdemat:benchmark:GridGeometry','Selected geometry differs from the affine definition.');
    assert(isequal(mesh.Resolution,resolution)&&mesh.NElements==prod(resolution)&& ...
        isequal(mesh.computeMeasure(),min(h)), ...
        'mdemat:benchmark:GridMetadata','The affine shape or mesh measure changed.');
    callbacks = {factory,@()mesh.computeMeasure(),@()publicGeometry(mesh,reference,ids)};
    for k = 1:numel(callbacks),callbacks{k}();end
    raw = zeros(options.repeats,numel(callbacks));
    for repeat = 1:options.repeats
        order = 1+mod((0:numel(callbacks)-1)+repeat-1,numel(callbacks));
        for k = order
            raw(repeat,k) = timeit(callbacks{k});
        end
        % Mathematical checks are outside every timed callback.
        fresh = factory();
        assert(isequal(publicGeometry(fresh,reference,ids),actual)&& ...
            isequal(fresh.computeMeasure(),min(h)), ...
            'mdemat:benchmark:GridGeometry','A measured construction changed its mathematical output.');
    end
    cases{c} = struct('Bounds',bounds,'Resolution',resolution,'Dimensions',d, ...
        'Cells',prod(resolution),'Names',names,'RawSeconds',raw, ...
        'MedianSeconds',median(raw,1),'SelectedElements',ids, ...
        'ReferencePoints',reference,'SelectedGeometrySHA256',byteDigest(typecast(actual(:),'uint8')), ...
        'SelectedGeometry',actual,'Measure',min(h), ...
        'LegacyAxisVectorBytes',8*sum(resolution+1), ...
        'LegacyConstantSpacingBytes',8*sum(resolution), ...
        'EndpointInputBytes',16*d,'PeakMemoryMeasured',false);
end
files = {which('mdemat.data.mesh.Grid'),[mfilename('fullpath'),'.m']};
identities = cell(size(files));
for k = 1:numel(files)
    stream = fopen(files{k},'rb');
    assert(stream>=0,'mdemat:benchmark:SourceRead','Cannot read benchmark source.');
    guard = onCleanup(@()fclose(stream));bytes=fread(stream,Inf,'*uint8');clear guard
    identities{k} = struct('Path',files{k},'SHA256',byteDigest(bytes));
end
report = struct('Schema','MdeMat.affineGridConstructionBenchmark','Version',1, ...
    'ToolboxVersion','1.0.0','Completed',true,'Release',version('-release'), ...
    'Computer',computer,'Repeats',options.repeats,'Cases',[cases{:}], ...
    'SourceIdentity',{identities},'TimingAssertion',false,'PeakMemoryMeasured',false, ...
    'Scope','Independent native baseline/current runs use the identical public API, coordinates and selected cells. Each complete geometry vector is checked against the affine definition and has a raw-byte certificate. Construction, mesh measure and selected collocation/Jacobians are timed separately with three or more timeit estimates. Workspace figures describe explicit axis/spacing arrays, excluding other factory work and required outputs; they are not allocator or process peaks. Explicit Vertices/Spacings requests still retain their original full output cost.');
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
end

function values = publicGeometry(mesh,reference,ids)
coordinates = mesh.collocate(reference,ids);
jacobian = mesh.computeElementJacobians(ids);
inverse = mesh.computeElementInverseJacobians(ids);
volume = mesh.computeElementJacobianDeterminants(ids);
surface = mesh.computeFaceJacobianDeterminants(ids,1);
values = [coordinates(:);jacobian(:);inverse(:);volume(:);surface(:)];
end

function values = affineGeometry(bounds,resolution,reference,ids)
d = numel(resolution);n = numel(ids);
lower = bounds(1:2:end);h = (bounds(2:2:end)-lower)./resolution;
shape = resolution;
if d==1,shape=[shape,1];end
subscripts = cell(1,d);[subscripts{:}] = ind2sub(shape,ids);
coordinates = zeros(d,size(reference,2),n);
for cellId = 1:n
    for axis = 1:d
        center = lower(axis)+(subscripts{axis}(cellId)-0.5)*h(axis);
        coordinates(axis,:,cellId) = center+h(axis)*reference(axis,:);
    end
end
jacobian = repmat(diag(h),1,1,n);
inverse = repmat(diag(1./h),1,1,n);
volume = repmat(prod(h),n,1);surface = repmat(prod(h(2:end)),n,1);
values = [coordinates(:);jacobian(:);inverse(:);volume(:);surface(:)];
end

function value = byteDigest(bytes)
algorithm = java.security.MessageDigest.getInstance('SHA-256');
algorithm.update(typecast(bytes(:),'int8'));
value = lower(reshape(dec2hex(typecast(algorithm.digest(),'uint8'),2).',1,[]));
end
