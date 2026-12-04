function report=benchmarkDgRegression(options)
%BENCHMARKDGREGRESSION Paired-source DG construction/operator/PDE study.
% Run this identical standalone helper in isolated baseline/current MATLAB
% processes. spaceFactory(resolution,degree) may supply the trusted factory
% of that source tree; degree means actual polynomial degree in this helper.
% Default calls are silent/nonwriting. Timings are warmed, one public call
% per sample, with rotating order. No speed or peak-memory claim is made.
arguments
    options.resolution (1,1) double {mustBeInteger,mustBePositive} = 16
    options.degree (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.degree,2)} = 2
    options.repetitions (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.repetitions,7)} = 7
    options.spaceFactory = []
    options.outputFile (1,1) string = ""
    options.verbose (1,1) logical = false
end
factory=options.spaceFactory;if isempty(factory),factory=@defaultSpace;end
assert(isa(factory,'function_handle'),'mdemat:benchmark:DgFactory','spaceFactory must be a pure function handle of resolution and degree.');
space=factory(options.resolution,options.degree);nd=2;
assert(space.NDims==nd&&space.NLocalDofs==(options.degree+1)^nd, ...
    'mdemat:benchmark:DgFactory','This paired study requires a two-dimensional tensor Qp scalar DG space.');
assembly=mdemat.custom.dg.AdjointAssembly(space,'dirichlet',{'boundary','right';'left',''});
exact=@(X)sum(X.^2,1);linear=@(X)1+sum(X,1);coefficient=@(X)1+.2*X(1,:)+.3*X(2,:);
problem=mdemat.application.elliptic.poissonProblem(-4,boundaryType="dirichlet",boundaryValue=exact);
adjointMatrix=assembly.assemblePair(eye(nd));boundaryLoad=assembly.assembleBoundaryPair(eye(nd),exact);
projection=mdemat.common.fem.projectField(space,exact);
multiplier=mdemat.common.fem.multiplicationMatrix(space,coefficient);
reference=space.Element.Volume.Nodes;physical=space.Mesh.collocate(reference);
weights=space.integrationWeights();constant=space.fit(1);linearCoefficients=space.fit(linear);
projectionError=norm(space.eval(reference,projection)-exact(physical).',Inf);
physicalIntegral=weights.'*projection;integralError=abs(physicalIntegral-2/3);
constantProductError=norm(space.eval(reference,multiplier*constant)-coefficient(physical).',Inf);
polynomialProductError=norm(space.eval(reference,multiplier*linearCoefficients)- ...
    (coefficient(physical).*linear(physical)).',Inf);
weightedProductIntegral=weights.'*(multiplier*linearCoefficients);
weightedIntegralError=abs(weightedProductIntegral-61/24);
ldg=completePoisson(space,problem,"ldg");pdg=completePoisson(space,problem,"pdg");
ldgErrors=poissonErrors(space,reference,physical,ldg);pdgErrors=poissonErrors(space,reference,physical,pdg);
assert(max([projectionError,integralError,constantProductError,polynomialProductError,weightedIntegralError,ldgErrors,pdgErrors])<3e-8, ...
    'mdemat:benchmark:DgOracle','The paired-source DG call failed an independent polynomial/integral/PDE oracle.');
assert(ldg.Execution.Converged&&pdg.Execution.Converged, ...
    'mdemat:benchmark:DgOracle','The complete LDG/PDG solver did not converge.');
stages=["FullFactoryAndSpace","AdjointMatrix","BoundaryLoad","ProjectField", ...
    "MultiplicationCallback","CompleteLDG","CompletePDG"];
callbacks={@()factory(options.resolution,options.degree),@()assembly.assemblePair(eye(nd)), ...
    @()assembly.assembleBoundaryPair(eye(nd),exact),@()mdemat.common.fem.projectField(space,exact), ...
    @()mdemat.common.fem.multiplicationMatrix(space,coefficient), ...
    @()completePoisson(space,problem,"ldg"),@()completePoisson(space,problem,"pdg")};
for stage=1:numel(stages),callbacks{stage}();end
raw=zeros(options.repetitions,numel(stages));order=zeros(size(raw));
for repetition=1:options.repetitions
    selected=1+mod((0:numel(stages)-1)+repetition-1,numel(stages));order(repetition,:)=selected;
    for stage=selected
        timer=tic;result=callbacks{stage}();raw(repetition,stage)=toc(timer); %#ok<NASGU>
    end
    if options.verbose,fprintf('DG %d x %d Q%d repetition %d/%d complete\n', ...
            options.resolution,options.resolution,options.degree,repetition,options.repetitions);end
end
retained=whos('reference','physical','weights','constant','linearCoefficients','adjointMatrix', ...
    'boundaryLoad','projection','multiplier','ldg','pdg');
identity=mdemat.utils.environment.versionInfo();
entries=["mdemat.custom.dg.AdjointAssembly","mdemat.common.fem.projectField", ...
    "mdemat.common.fem.multiplicationMatrix","mdemat.application.elliptic.solvePoisson"];
paths=strings(size(entries));for k=1:numel(entries),paths(k)=string(which(entries(k)));end
report=struct('SchemaVersion',1,'Study',"Paired isolated-source compiled DG regression", ...
    'SourceVersion',identity.ToolboxVersion,'MATLAB',version,'Release',version('-release'), ...
    'Computer',computer,'CPU',cpuMetadata(),'Factory',string(func2str(factory)), ...
    'SourceEntries',entries,'SourcePaths',paths,'WorkingDirectory',string(pwd), ...
    'GeneratedAt',string(datetime('now',TimeZone='UTC',Format="yyyy-MM-dd'T'HH:mm:ss'Z'")), ...
    'Resolution',[options.resolution,options.resolution],'Degree',options.degree, ...
    'Cells',space.NMeshElements,'LocalDofs',space.NLocalDofs,'GlobalDofs',space.NGlobalDofs, ...
    'Repetitions',options.repetitions,'WarmupCallsPerStage',1,'Stages',stages, ...
    'RawSeconds',raw,'MeasurementOrder',order,'MedianSeconds',median(raw,1), ...
    'MinimumSeconds',min(raw,[],1),'MaximumSeconds',max(raw,[],1), ...
    'HeldArrayNames',string({retained.name}),'HeldArrayBytes',[retained.bytes], ...
    'HeldNamedBytes',sum([retained.bytes]), ...
    'Checks',struct('ProjectionMaxError',projectionError,'PhysicalIntegral',physicalIntegral, ...
        'PhysicalIntegralError',integralError,'ConstantProductMaxError',constantProductError, ...
        'PolynomialProductMaxError',polynomialProductError,'ProductIntegral',weightedProductIntegral, ...
        'ProductIntegralError',weightedIntegralError,'LdgValueMaxError',ldgErrors(1), ...
        'LdgGradientMaxError',ldgErrors(2),'PdgValueMaxError',pdgErrors(1),'PdgGradientMaxError',pdgErrors(2), ...
        'LdgRelativeResidual',ldg.Execution.RelativeResidual,'PdgRelativeResidual',pdg.Execution.RelativeResidual), ...
    'TimingScope',"Identical helper and public calls in isolated source processes; one warmed full call per raw sample. Construction includes mesh, local expansion and Space factory. Adjoint/load/project/multiplier calls retain their public semantics. Complete LDG/PDG returns the same potential, every gradient coefficient column and execution report; errors are checked before timing.", ...
    'StorageScope',"WHOS bytes for named retained arrays/plain result records only. Counts may include shared copy-on-write storage and exclude Space/assembly handle internals, timed construction outputs, arithmetic temporaries, allocator overhead and process memory.", ...
    'PeakMeasured',false,'PerformanceThresholdAsserted',false, ...
    'ComparisonScope',"Raw source-specific measurements only; compare paired baseline/current reports on the same machine and thread configuration.");
if strlength(options.outputFile)>0
    fid=fopen(options.outputFile,'w');assert(fid>=0,'mdemat:benchmark:DgOutput','Cannot write benchmark output.');
    guard=onCleanup(@()fclose(fid));fprintf(fid,'%s\n',jsonencode(report,PrettyPrint=true));clear guard
end
end
function space=defaultSpace(resolution,degree)
mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1],[resolution,resolution]);
space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(2,degree));
end
function output=completePoisson(space,problem,method)
[solution,execution]=mdemat.application.elliptic.solvePoisson(problem,space,method=method);
output=struct('Solution',solution,'Execution',execution);
end
function errors=poissonErrors(space,reference,physical,output)
u=space.eval(reference,output.Solution.U);q=space.eval(reference,output.Solution.Q);
errors=[max(abs(u-sum(physical.^2,1).'),[],'all'),max(abs(q-2*physical.'),[],'all')];
end
function metadata=cpuMetadata()
% Querying thread/CPU metadata does not alter the active configuration.
threadLimit=maxNumCompThreads;detectedCores=NaN;
try,evalc('detectedCores=feature(''numcores'');');catch,end
model=string(getenv('PROCESSOR_IDENTIFIER'));
if isfile('/proc/cpuinfo')
    description=fileread('/proc/cpuinfo');tokens=regexp(description,'model name\s*:\s*([^\r\n]+)','tokens','once');
    if ~isempty(tokens),model=string(tokens{1});end
end
metadata=struct('Model',model,'MaxNumCompThreads',threadLimit,'DetectedCores',detectedCores, ...
    'OMP_NUM_THREADS',string(getenv('OMP_NUM_THREADS')),'MKL_NUM_THREADS',string(getenv('MKL_NUM_THREADS')), ...
    'OPENBLAS_NUM_THREADS',string(getenv('OPENBLAS_NUM_THREADS')));
end
