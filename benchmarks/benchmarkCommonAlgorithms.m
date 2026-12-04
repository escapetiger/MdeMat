function study=benchmarkCommonAlgorithms(options)
%BENCHMARKCOMMONALGORITHMS Common numerical algorithm measurements in one source tree.
% Run each source tree in a separate fresh MATLAB process.
% Use matching inputs, tolerances, MATLAB and thread settings for comparisons.
% Each case has an untimed independent oracle, a warmup and three TIMEIT
% estimates. Construction/setup, callback instrumentation and validation are
% outside the measured call unless the case explicitly measures construction.
% No hardware timing threshold or unmeasured speed/memory claim is made.
arguments
    options.repetitions (1,1) double {mustBeFinite,mustBeInteger, ...
        mustBeGreaterThanOrEqual(options.repetitions,3)} = 3
    options.seed (1,1) double {mustBeFinite,mustBeInteger,mustBeNonnegative} = 20261108
    options.includeSpectral (1,1) logical = true
    options.includeKrylov (1,1) logical = true
end
oldRandom=rng; randomGuard=onCleanup(@()rng(oldRandom));
builders={@lowRankCase,@polytopeCase,@lobattoCase,@multilevelCase};
names={'adaptive-low-rank','convex-polytope','lobatto-rule','multilevel-finest'};
if options.includeSpectral
    builders{end+1}=@spectralCase; names{end+1}='spectral-construction';
end
if options.includeKrylov
    builders{end+1}=@krylovCase; names{end+1}='fgmres-solve';
end
builders{end+1}=@blockZeroCase; names{end+1}='sparse-block-zero-cells';
cases=cell(1,numel(builders));
for index=1:numel(builders)
    seed=options.seed+index-1; rng(seed,'twister');
    try
        cases{index}=builders{index}(options.repetitions);
        cases{index}.Seed=seed;
    catch failure
        % Preserve a failed workload and continue; never report it as timed.
        cases{index}=struct('Name',names{index},'Status','FAILED','Seed',seed, ...
            'Failure',struct('Identifier',failure.identifier,'Message',failure.message, ...
            'Stack',{failure.stack}));
    end
end
study=struct('Schema','mdemat.benchmarkCommonAlgorithms.v1', ...
    'MATLAB',version,'Release',version('-release'),'Computer',computer, ...
    'Architecture',computer('arch'),'ComputationThreads',maxNumCompThreads(), ...
    'GeneratedAtUTC',char(datetime('now',TimeZone='UTC',Format="yyyy-MM-dd'T'HH:mm:ss'Z'")), ...
    'Options',options,'Cases',{cases}, ...
    'AllCasesCompleted',all(cellfun(@(record)strcmp(record.Status,'COMPLETED'),cases)), ...
    'TimingMethod','Three or more separately invoked timeit(callback,1) estimates after a warmup; raw seconds retained.', ...
    'ComparisonScope','Same workload runner on separate source-tree processes; compare raw cases only with matching inputs, tolerances, MATLAB and thread settings.', ...
    'MemoryScope','Explicit named-array payload/model only; no process peak, allocation count or exclusive copy-on-write measurement.', ...
    'TimingAssertion',false,'PeakMeasured',false);
end

function result=lowRankCase(repetitions)
setup=tic;
nx=512; nv=384; rank=16; forcingRank=8; step=.125; steps=4;
mx=linspace(1,2,nx)'; mv=linspace(1,3,nv)';
[ux,~]=qr(randn(nx,rank+forcingRank)+1i*randn(nx,rank+forcingRank),0);
[vv,~]=qr(randn(nv,rank+forcingRank)+1i*randn(nv,rank+forcingRank),0);
ux=ux./sqrt(mx); vv=vv./sqrt(mv);
leftMetric=spdiags(mx,0,nx,nx); rightMetric=spdiags(mv,0,nv,nv);
initialCore=diag(linspace(1,.1,rank)); forcingCore=diag(linspace(.3,.05,forcingRank));
initial=mdemat.data.lowrank.MatrixFactors(ux(:,1:rank),initialCore,vv(:,1:rank), ...
    LeftMetric=leftMetric,RightMetric=rightMetric);
forcing=mdemat.data.lowrank.MatrixFactors(ux(:,rank+1:end),forcingCore,vv(:,rank+1:end), ...
    LeftMetric=leftMetric,RightMetric=rightMetric);
rhs=@(~,~)forcing;
call=@()mdemat.common.lowrank.evolveAdaptive(initial,rhs,[0,steps*step],step, ...
    RelativeTolerance=1e-12,MaxRank=rank+forcingRank,storeHistory=false);
setupSeconds=toc(setup);
[actual,execution]=mdemat.common.lowrank.evolveAdaptive(initial,rhs,[0,steps*step],step, ...
    RelativeTolerance=1e-12,MaxRank=rank+forcingRank,storeHistory=false);
reference=initial.materialize()+steps*step*forcing.materialize();
error=norm(sqrt(mx).*(actual.materialize()-reference).*sqrt(mv).','fro')/ ...
    norm(sqrt(mx).*reference.*sqrt(mv).','fro');
assert(execution.Completed && execution.Steps==steps && ...
    execution.AllCompressionTolerancesMet && error<=3e-12, ...
    'mdemat:benchmark:LowRankOracle','Weighted manufactured constant-forcing evolution failed.');
storage=whos('ux','vv','initialCore','forcingCore','leftMetric','rightMetric');
input=struct('Rows',nx,'Columns',nv,'InitialRank',rank,'ForcingRank',forcingRank, ...
    'RankCap',rank+forcingRank,'Steps',steps,'Step',step,'RelativeTolerance',1e-12, ...
    'FloatingClass','complex double','Metrics','fixed sparse positive diagonal', ...
    'StoreHistory',false,'NamedNumericInputBytes',sum([storage.bytes]));
validation=struct('WeightedRelativeError',error,'Oracle','F(T)=F0+T*constant forcing, independently expanded for validation only', ...
    'Completed',execution.Completed,'Steps',execution.Steps,'FinalRank',actual.Rank, ...
    'AllCompressionTolerancesMet',execution.AllCompressionTolerancesMet);
result=measure('adaptive-low-rank','application',input,validation,call,repetitions,setupSeconds, ...
    'Complete four-step public evolution: validation, factor preparation, every weighted QR/SVD and result reporting included; initial factors/metrics and dense oracle excluded.');
end

function result=polytopeCase(repetitions)
setup=tic;
faces=64; points=65536; angle=2*pi*(0:faces-1)/faces;
vertices=[cos(angle);sin(angle)];
connectivity=arrayfun(@(index)[index,mod(index,faces)+1],1:faces,UniformOutput=false);
polytope=mdemat.data.geometry.Polytope(vertices,connectivity);
query=2.5*(rand(2,points)-.5);
query(:,1:4)=[zeros(2,1),vertices(:,1),(vertices(:,1)+vertices(:,2))/2,[2;0]];
tolerance=1e-12;
call=@()mdemat.common.geometry.classifyPolytope(polytope,query,tolerance=tolerance);
setupSeconds=toc(setup);
[inside,boundary,outside]=mdemat.common.geometry.classifyPolytope(polytope,query,tolerance=tolerance);
% Independent regular-polygon halfspaces have analytic unit normals and
% apothem; do not derive them with the production facet/nullspace routine.
signed=-Inf(1,points); apothem=cos(pi/faces);
for index=1:faces
    normalAngle=angle(index)+pi/faces;
    signed=max(signed,cos(normalAngle)*query(1,:)+sin(normalAngle)*query(2,:)-apothem);
end
expectedClosed=signed<=tolerance; expectedInside=signed< -tolerance;
mismatches=nnz(inside~=expectedInside)+nnz(boundary~=(expectedClosed & ~expectedInside))+ ...
    nnz(outside~=~expectedClosed);
assert(mismatches==0,'mdemat:benchmark:PolytopeOracle','Classification disagrees with analytic polygon halfspaces.');
input=struct('Dimension',2,'Faces',faces,'QueryPoints',points,'Tolerance',tolerance, ...
    'NamedQueryBytes',8*numel(query),'FullDistanceTableModelBytes',8*faces*points, ...
    'StreamedDistanceVectorModelBytes',8*points,'BufferModelIsMeasuredPeak',false);
validation=struct('PartitionMismatches',mismatches,'InsideCount',nnz(inside), ...
    'BoundaryCount',nnz(boundary),'OutsideCount',nnz(outside),'Oracle','Analytic regular-polygon unit halfspaces');
result=measure('convex-polytope','application',input,validation,call,repetitions,setupSeconds, ...
    'One complete public classification, including unchanged convexity/facet-cover preparation; input polygon/query generation and analytic oracle excluded.');
end

function result=lobattoCase(repetitions)
setup=tic;
points=512; domain=mdemat.data.geometry.Orthotope([-1,1]);
rule=mdemat.common.integrate.GaussLobattoRule(1);
call=@()rule.generate(domain,points);
setupSeconds=toc(setup);
[nodes,weights]=rule.generate(domain,points);
powers=[0,1,2,8,20,2*points-4]; moments=zeros(size(powers)); exact=moments;
for index=1:numel(powers)
    moments(index)=sum(weights.*nodes.^powers(index));
    if mod(powers(index),2)==0, exact(index)=2/(powers(index)+1); end
end
error=max(abs(moments-exact));
assert(isequal(nodes([1,end]),[-1,1]) && all(diff(nodes)>0) && ...
    all(weights>0) && error<=2e-12, ...
    'mdemat:benchmark:LobattoOracle','Lobatto endpoints/order/positive weights or polynomial exactness failed.');
input=struct('Points',points,'Interval',[-1,1],'FloatingClass','double', ...
    'PolynomialPowers',powers,'RecurrenceTableModelBytes',8*points*points, ...
    'TerminalRecurrenceVectorModelBytes',8*3*points,'BufferModelIsMeasuredPeak',false);
validation=struct('PolynomialMoments',moments,'ExactMoments',exact,'MaxAbsoluteMomentError',error, ...
    'WeightSum',sum(weights),'MinimumWeight',min(weights));
result=measure('lobatto-rule','construction',input,validation,call,repetitions,setupSeconds, ...
    'Public node/weight generation, all root iterations and accepted-node recurrence; immutable rule/domain construction and polynomial oracle excluded.');
end

function result=multilevelCase(repetitions)
setup=tic;
levels=5; basePoints=[6,6];
integrator=mdemat.common.integrate.MultiLevelIntegrator( ...
    mdemat.common.integrate.GaussLegendreRule(2),nLevels=levels);
integrator.setPoints(mdemat.data.geometry.Orthotope([0,1,0,1]),basePoints);
calls=0; evaluated=0;
integrand=@(x)[exp(x(1,:)).*cos(x(2,:));x(1,:).^2+x(2,:).^2];
call=@()integrator.integrate(integrand,useExtrapolation=false);
setupSeconds=toc(setup);
actual=integrator.integrate(@counted,useExtrapolation=false);
exact=[expm1(1)*sin(1);2/3]; error=norm(actual-exact,Inf);
assert(error<=2e-12,'mdemat:benchmark:MultilevelOracle','Finest composite integration failed its analytic integral.');
counts=arrayfun(@(child)child.NPoints,integrator.Integrators);
input=struct('Dimension',2,'Levels',levels,'BasePointsPerDirection',basePoints, ...
    'StoredPointsPerLevel',counts,'TotalStoredPoints',sum(counts),'FinestPoints',counts(end), ...
    'Components',2,'UseExtrapolation',false);
validation=struct('Value',actual,'ExactValue',exact,'AbsoluteErrorInf',error, ...
    'UntimedCallbackCalls',calls,'UntimedEvaluatedPoints',evaluated, ...
    'CallbackInstrumentationDuringTiming',false);
result=measure('multilevel-finest','application',input,validation,call,repetitions,setupSeconds, ...
    'Integrate a callback on preconstructed composite levels with useExtrapolation=false; point setup and counted oracle excluded.');
    function value=counted(x)
        calls=calls+1; evaluated=evaluated+size(x,2); value=integrand(x);
    end
end

function result=spectralCase(repetitions)
setup=tic;
degree=64; points=96;
basis=mdemat.data.function.LegendreBasis(degree,isNormalized=true);
domain=mdemat.data.geometry.Orthotope([-1,1]); rule=mdemat.common.integrate.GaussLegendreRule(1);
[nodes,weights]=rule.generate(domain,points); measureInfo=rule.measureInfo();
call=@()buildSpectral(basis,domain,rule,nodes,weights,measureInfo);
setupSeconds=toc(setup);
space=call(); gramError=norm(space.Mass-eye(degree+1),'fro');
counter=mdematbenchmark.CountingBasis(basis);
instrumented=buildSpectral(counter,domain,rule,nodes,weights,measureInfo);
assert(gramError<=3e-11 && counter.EvaluationCalls>=1 && ...
    norm(instrumented.Mass-space.Mass,'fro')<=1e-13, ...
    'mdemat:benchmark:SpectralOracle','Normalized Legendre Gram/sample construction failed.');
input=struct('Degree',degree,'Modes',degree+1,'Points',points,'BasisClass',class(basis), ...
    'Interval',[-1,1],'BasisSampleTableBytes',8*(degree+1)*points);
validation=struct('GramIdentityErrorFro',gramError,'UntimedBasisEvalCalls',counter.EvaluationCalls, ...
    'UntimedEvaluatedPoints',counter.EvaluatedPoints,'CounterDuringTiming',false, ...
    'Oracle','Orthonormal Legendre Gram is identity; instrumented/uninstrumented construction agree');
result=measure('spectral-construction','construction',input,validation,call,repetitions,setupSeconds, ...
    'Fresh Integrator workspace, setData and SpectralSpace/approximator Gram construction from precomputed nodes and a preconstructed basis; rule generation/counter excluded.');
end

function space=buildSpectral(basis,domain,rule,nodes,weights,measureInfo)
projection=mdemat.common.integrate.Integrator(rule); projection.setData(nodes,weights);
space=mdemat.common.spm.SpectralSpace(basis,domain,measureInfo,projection);
end

function result=krylovCase(repetitions)
setup=tic;
n=240; e=ones(n,1); matrix=spdiags([-.5*e,3*e,-e],-1:1,n,n);
answer=sin((1:n)'*pi/(n+1)); source=matrix*answer; inverse=@(value)value/3;
call=@()mdemat.common.linalg.solveKrylov(matrix,source,method="fgmres",right=inverse, ...
    restart=30,maxIter=6,tol=1e-10);
setupSeconds=toc(setup);
[actual,execution]=mdemat.common.linalg.solveKrylov(matrix,source,method="fgmres",right=inverse, ...
    restart=30,maxIter=6,tol=1e-10);
residual=norm(source-matrix*actual)/norm(source); error=norm(actual-answer)/norm(answer);
assert(execution.converged && residual<=1e-10 && error<=1e-9, ...
    'mdemat:benchmark:KrylovOracle','FGMRES manufactured linear root failed its independent true residual.');
input=struct('Unknowns',n,'MatrixNnz',nnz(matrix),'Restart',30,'MaxCycles',6, ...
    'RelativeTolerance',1e-10,'RightInverse','fixed scalar inverse action v/3', ...
    'FloatingClass','double');
validation=struct('TrueRelativeResidual',residual,'RelativeSolutionError',error, ...
    'Converged',execution.converged,'TotalIterations',execution.totalIterations, ...
    'OperatorApplications',execution.operatorApplications,'PreconditionerApplications',execution.preconditionerApplications);
result=measure('fgmres-solve','application',input,validation,call,repetitions,setupSeconds, ...
    'Complete public FGMRES solve with true-residual reporting and fixed right inverse; manufactured matrix/RHS setup and independent oracle excluded.');
end

function result=blockZeroCase(repetitions)
setup=tic;
n=1024; blocks=repmat({sparse(2,2)},n,n);
for index=1:n, blocks{index,index}=speye(2); end
call=@()mdemat.common.linalg.block(blocks);
setupSeconds=toc(setup);
actual=call(); reference=speye(2*n); difference=nnz(actual-reference);
assert(issparse(actual) && isequal(size(actual),[2*n,2*n]) && difference==0, ...
    'mdemat:benchmark:SparseBlockOracle','Zero-heavy sparse blocks failed the independent identity oracle.');
input=struct('BlockRows',n,'BlockColumns',n,'CellCount',n^2,'BlockShape',[2,2], ...
    'NonzeroCells',n,'ZeroCells',n^2-n,'OutputShape',[2*n,2*n], ...
    'CellReferencePayloadModelBytes',8*n^2,'FloatingClass','sparse real double', ...
    'InputGenerationDuringTiming',false);
validation=struct('IsSparse',issparse(actual),'OutputNnz',nnz(actual), ...
    'DifferenceNonzeros',difference,'Oracle','Independent speye(2048)');
result=measure('sparse-block-zero-cells','application',input,validation,call,repetitions,setupSeconds, ...
    'Complete public block(A) including size inference, input validation, storage checks and sparse assembly on 1024-by-1024 two-by-two sparse cells; input construction and speye oracle excluded.');
end

function result=measure(name,stage,input,validation,call,repetitions,setupSeconds,scope)
warm=call(); %#ok<NASGU> Retain a returned value during warmup, as TIMEIT does.
seconds=zeros(1,repetitions);
for repetition=1:repetitions, seconds(repetition)=timeit(call,1); end
result=struct('Name',name,'Status','COMPLETED','Stage',stage,'Input',input, ...
    'Validation',validation,'SetupSecondsOutsideTiming',setupSeconds,'RawSeconds',seconds, ...
    'MedianSeconds',median(seconds),'MinimumSeconds',min(seconds),'MaximumSeconds',max(seconds), ...
    'StandardDeviationSeconds',std(seconds),'TimingScope',scope,'TimingAssertion',false);
% Profile only after TIMEIT, once on the same callback. Its instrumented
% times are diagnostic call-count evidence, not comparison timing ratios.
result.Profile=profileCall(call);
if ~strcmp(result.Profile.Status,'COMPLETED'), result.Status='FAILED'; end
end

function snapshot=profileCall(call)
try
    profile('clear'); timer=tic;
    profile('on'); guard=onCleanup(@()profile('off'));
    value=call(); %#ok<NASGU> Match the one-output timed call.
    profile('off'); elapsed=toc(timer);
    data=profile('info'); table=data.FunctionTable;
    [~,order]=sort([table.TotalTime],'descend');
    top=order(1:min(25,numel(order)));
    expression='compress|weightedQr|terminalLegendre|LegendreBasis|evalImpl|Integrator.*integrate|SpectralSpace|flexibleGmres|block';
    chosen=find(cellfun(@(name)~isempty(regexp(name,expression,'once')),{table.FunctionName}));
    selected=chosen(1:min(64,numel(chosen)));
    snapshot=struct('Status','COMPLETED','WallSecondsIncludingProfiler',elapsed, ...
        'FunctionTableEntries',numel(table),'TopFunctions',profileRows(table(top)), ...
        'SelectedFunctions',profileRows(table(selected)), ...
        'SelectedFunctionsTruncated',numel(selected)<numel(chosen), ...
        'TopFunctionLimit',25,'SelectedFunctionLimit',64, ...
        'Scope','One representative one-output callback after timeit; includes profiler initialization/instrumentation overhead. Bounded function/count summary, no history or allocation tracing.', ...
        'UseForSpeedRatio',false);
catch failure
    profile('off');
    snapshot=struct('Status','FAILED','UseForSpeedRatio',false, ...
        'Failure',struct('Identifier',failure.identifier,'Message',failure.message,'Stack',{failure.stack}));
end
end

function rows=profileRows(table)
rows=struct('Function',{},'File',{},'Calls',{},'SecondsWithProfiler',{});
for index=1:numel(table)
    rows(index)=struct('Function',table(index).FunctionName,'File',table(index).FileName, ...
        'Calls',table(index).NumCalls,'SecondsWithProfiler',table(index).TotalTime);
end
end
