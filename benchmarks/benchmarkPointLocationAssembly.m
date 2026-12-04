function report = benchmarkPointLocationAssembly(options)
%BENCHMARKPOINTLOCATIONASSEMBLY Public all-incidence queries and CSR records.
%   Preparation and complete queries are separate. Repeated interior queries,
%   shared grid vertices and bounded coincident-cell stress all have analytic
%   coordinates/incidences. No private assembly kernel bypasses real stages.
arguments
    options.repeats (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.repeats,3)} = 3
    options.gridQueries (1,1) double {mustBeInteger,mustBePositive} = 4096
    options.simplexQueries (1,1) double {mustBeInteger,mustBePositive} = 256
    options.simplexCopies (1,1) double {mustBeInteger,mustBePositive} = 128
    options.outputFile (1,1) string = ""
end
cases = cell(1,3);
for c = 1:3
    if c<=2
        mesh = mdemat.data.mesh.Grid.uniform([0,1,0,1,0,1],[8,8,8]);
        factory = @()mdemat.common.geometry.GridPointLocator(mesh);
        np = options.gridQueries;d = 3;convention = "gridCentered";
        if c==1
            name = "GridInterior";points = repmat([.53125;.53125;.53125],1,np);
            cells = 293;xi = [-.25;-.25;-.25];
        else
            name = "GridSharedVertex";points = repmat([.5;.5;.5],1,np);
            [x,y,z] = ndgrid([4,5],[4,5],[4,5]);
            multi = [x(:),y(:),z(:)];
            cells = (multi(:,1)+(multi(:,2)-1)*8+(multi(:,3)-1)*64).';
            xi = (4.5-multi).';
        end
    else
        d = 2;np = options.simplexQueries;ne = options.simplexCopies;
        vertices = repmat([0,0;1,0;0,1],ne,1);
        elements = reshape(1:3*ne,3,[]).';
        mesh = mdemat.data.mesh.Triangulation(vertices,elements);
        factory = @()mdemat.common.geometry.SimplexPointLocator(mesh);
        name = "IndependentCoincidentSimplexes";
        points = repmat([.25;.25],1,np);cells = 1:ne;xi = repmat([.25;.25],1,ne);
        convention = "simplexUnit";
    end
    expected = exactLocation(points,cells,xi,convention);
    prepared = factory();actual = prepared.locate(points);
    assert(isequal(actual,expected),'mdemat:benchmark:PointLocation', ...
        'A complete public location record differs from its geometric definition.');
    raw = zeros(options.repeats,2);
    for repeat = 1:options.repeats
        timer = tic;fresh = factory();raw(repeat,1) = toc(timer);
        assert(fresh.NElements==mesh.NElements&&fresh.NDims==d, ...
            'mdemat:benchmark:PointLocation','Preparation changed mesh dimensions.');
        timer = tic;value = prepared.locate(points);raw(repeat,2) = toc(timer);
        assert(isequal(value,expected),'mdemat:benchmark:PointLocation', ...
            'A measured query changed its incidences or reference coordinates.');
    end
    incidences = numel(actual.Cells);
    certificate = [actual.PointIndices,actual.Cells,actual.ReferenceCoordinates(:).', ...
        actual.Offsets,double(actual.Outside)];
    cases{c} = struct('Name',name,'Dimensions',d,'Cells',mesh.NElements, ...
        'QueryPoints',np,'Incidences',incidences,'Names',["Preparation","Locate"], ...
        'RawSeconds',raw,'MedianSeconds',median(raw,1),'PreparedBytes',prepared.PreparedBytes, ...
        'RecordSHA256',byteDigest(typecast(certificate(:),'uint8')), ...
        'ExactGeometricOraclePassed',true,'GlobalSortingTableBytes',16*incidences, ...
        'GlobalPermutationIndexBytes',8*incidences,'GlobalReferenceReorderBytes',8*d*incidences, ...
        'GlobalIdReorderBytes',16*incidences,'LegacyCountOnesBytes',8*incidences, ...
        'OrderCheckDifferenceVectorsBytes',16*max(0,incidences-1), ...
        'OrderCheckLogicalVectorsBytes',3*max(0,incidences-1),'PeakMemoryMeasured',false);
end
files = {which('mdemat.common.geometry.PointLocator'), ...
    which('mdemat.common.geometry.GridPointLocator'), ...
    which('mdemat.common.geometry.SimplexPointLocator'),[mfilename('fullpath'),'.m']};
identities = cell(size(files));
for k = 1:numel(files)
    stream = fopen(files{k},'rb');assert(stream>=0,'mdemat:benchmark:SourceRead','Cannot read source.');
    guard = onCleanup(@()fclose(stream));bytes=fread(stream,Inf,'*uint8');clear guard
    identities{k} = struct('Path',files{k},'SHA256',byteDigest(bytes));
end
report = struct('Schema','MdeMat.pointLocationAssemblyBenchmark','Version',1, ...
    'ToolboxVersion','1.0.0','Completed',true,'Release',version('-release'),'Computer',computer, ...
    'Repeats',options.repeats,'Cases',[cases{:}],'SourceIdentity',{identities}, ...
    'TimingAssertion',false,'PeakMemoryMeasured',false, ...
    'Scope','Three or more complete native public calls per case, with identical analytic records checked before timing and after every measured query. Preparation excludes mesh construction; query times include all real candidate/mapping stages, validation and final record assembly. Independent coincident simplexes deliberately stress the all-incidence contract and are not a typical non-overlapping PDE mesh. Workspace fields separately model old global sort/reorder arrays and conservative complete-vector ordering-check arrays. They are not simultaneous allocator or process peaks; JIT/temp lifetimes are not measured. Baseline/current source runs are separate; no speedup is inferred without comparing their raw samples.');
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
end

function location = exactLocation(points,cells,xi,convention)
np = size(points,2);hits = numel(cells);
location = struct('PointIndices',repelem(1:np,hits),'Cells',repmat(cells,1,np), ...
    'ReferenceCoordinates',repmat(xi,1,np),'Offsets',1+(0:np)*hits, ...
    'Outside',false(1,np),'ReferenceConvention',convention,'PointCount',np, ...
    'Coordinates',points,'Tolerance',0);
end

function value = byteDigest(bytes)
algorithm = java.security.MessageDigest.getInstance('SHA-256');
algorithm.update(typecast(bytes(:),'int8'));
value = lower(reshape(dec2hex(typecast(algorithm.digest(),'uint8'),2).',1,[]));
end
