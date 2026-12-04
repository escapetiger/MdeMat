function report=runCommonCoreBenchmark(sourceRoot,outputFile,options)
%RUNCOMMONCOREBENCHMARK Measure one selected toolbox in a fresh MATLAB process.
% Add only this buildUtilities folder before calling. SOURCE ROOT needs its
% toolbox directory; no project startup, resource export or optional vendors
% are required. This shared runner and sibling benchmarks come from the
% candidate checkout, even when SOURCE ROOT is the frozen baseline checkout.
% Invoke baseline and candidate in separate MATLAB -batch processes.
arguments
    sourceRoot (1,1) string
    outputFile (1,1) string
    options.label (1,1) string = "unlabelled"
    options.repetitions (1,1) double {mustBeFinite,mustBeInteger, ...
        mustBeGreaterThanOrEqual(options.repetitions,3)} = 3
    options.seed (1,1) double {mustBeFinite,mustBeInteger,mustBeNonnegative} = 20261108
    options.threads (1,1) double {mustBeFinite,mustBeInteger,mustBePositive} = 1
end
loaded=inmem('-completenames');
assert(~any(contains(string(loaded),filesep+"+mdemat"+filesep)), ...
    'mdemat:benchmark:FreshProcess','MdeMat code is already loaded; use a fresh MATLAB process.');
assert(isfolder(fullfile(sourceRoot,'toolbox','+mdemat')), ...
    'mdemat:benchmark:SourceRoot','sourceRoot must contain toolbox/+mdemat.');
assert(~isfile(outputFile),'mdemat:benchmark:EvidenceExists','Choose a new evidence file; historical results are not overwritten.');
sharedRoot=fileparts(fileparts(mfilename('fullpath')));
originalPath=path; pathGuard=onCleanup(@()path(originalPath));
restoredefaultpath;
addpath(fullfile(sourceRoot,'toolbox'));
addpath(fullfile(sharedRoot,'benchmarks'));
resolved=which('mdemat.common.lowrank.evolveAdaptive');
assert(startsWith(string(resolved),fullfile(sourceRoot,'toolbox'),IgnoreCase=ispc), ...
    'mdemat:benchmark:SourceResolution','Selected MdeMat source did not resolve from sourceRoot.');
previousThreads=maxNumCompThreads(options.threads);
threadGuard=onCleanup(@()maxNumCompThreads(previousThreads));
report=benchmarkCommonAlgorithms(repetitions=options.repetitions,seed=options.seed);
report.SourceLabel=char(options.label); report.SourceRoot=char(sourceRoot);
report.RunnerRoot=sharedRoot; report.ResolvedEvolution=resolved;
report.ProcessIsolation='One selected source tree in this process; caller must start another process for the other source.';
relative={fullfile('+common','+lowrank','evolveAdaptive.m'), ...
    fullfile('+common','+lowrank','compress.m'),fullfile('+common','+geometry','classifyPolytope.m'), ...
    fullfile('+common','+integrate','GaussLobattoRule.m'),fullfile('+common','+integrate','MultiLevelIntegrator.m'), ...
    fullfile('+common','+spm','SpectralSpace.m'),fullfile('+common','+linalg','solveKrylov.m'), ...
    fullfile('+common','+linalg','private','flexibleGmres.m'),fullfile('+common','+linalg','block.m')};
sources=cell(1,numel(relative));
for index=1:numel(relative)
    selected=fullfile(sourceRoot,'toolbox','+mdemat',relative{index});
    sources{index}=struct('RelativePath',strrep(relative{index},filesep,'/'),'SHA256',sha256(selected));
end
report.EntrySourceIdentities=[sources{:}];
report.BenchmarkSHA256=sha256(fullfile(sharedRoot,'benchmarks','benchmarkCommonAlgorithms.m'));
report.RunnerSHA256=sha256(mfilename('fullpath')+".m");
report.CounterSHA256=sha256(fullfile(sharedRoot,'benchmarks','+mdematbenchmark','CountingBasis.m'));
folder=fileparts(outputFile); if strlength(folder)>0 && ~isfolder(folder), mkdir(folder); end
fid=fopen(outputFile,'w','n','UTF-8');
assert(fid>=0,'mdemat:benchmark:EvidenceOutput','Cannot create benchmark evidence.');
fileGuard=onCleanup(@()fclose(fid)); fprintf(fid,'%s\n',jsonencode(report,PrettyPrint=true)); clear fileGuard
assert(report.AllCasesCompleted,'mdemat:benchmark:FailedCase', ...
    'One or more benchmark workloads failed; the evidence preserves each failure.');
end

function value=sha256(file)
fid=fopen(file,'rb');
assert(fid>=0,'mdemat:benchmark:SourceIdentity','Cannot read benchmark/source identity: %s',file);
guard=onCleanup(@()fclose(fid)); bytes=fread(fid,Inf,'*uint8');
digest=java.security.MessageDigest.getInstance('SHA-256'); digest.update(typecast(bytes,'int8'));
value=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2).',1,[]));
end
