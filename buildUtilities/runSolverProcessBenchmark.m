function report = runSolverProcessBenchmark(options)
%RUNSOLVERPROCESSBENCHMARK Paired equal-accuracy process and action timings.
%   Native TIMEIT samples are retained. No performance quota or assumed
%   speedup is used. Output/storage counts exclude MATLAB allocator overhead.
arguments
    options.outputFile (1,1) string = ""
    options.repeats (1,1) double {mustBeInteger,mustBePositive} = 3
end
rngBefore=rng;guard=onCleanup(@()rng(rngBefore));rng(716,'twister');
cases=struct('Name',{},'ReferenceSeconds',{},'CandidateSeconds',{}, ...
    'DifferenceNorm',{},'ReferenceRetainedEntries',{},'CandidateRetainedEntries',{},'Scope',{});

% Compare an explicit dense rank-one scattering matrix with its factor action.
n=512;r=8;weights=rand(n,1);X=randn(n,r)+1i*randn(n,r);
R=ones(n,1)*weights.'/sum(weights)-eye(n);
reference=@()R*X; candidate=@()ones(n,1)*((weights.'*X)/sum(weights))-X;
addCase('rank-one velocity action',reference,candidate,n*n,n*r, ...
    'Same complex factor action; candidate excludes a retained dense nv-by-nv operator.');

% Bounded row evaluation versus a reusable interpolation map: both are useful
% regimes. Record setup separately; cached-map application does not include it.
x=cos((0:31)'*pi/31);q=linspace(-1,1,2000)';Y=[x.^3,sin(x)];
w=mdemat.common.interpolate.barycentricWeights(x);
T=mdemat.common.interpolate.barycentricMatrix(x,w,q);
reference=@()mdemat.common.interpolate.barycentric(x,w,Y,q);
candidate=@()T*Y;
addCase('fixed-query interpolation application',reference,candidate,numel(w),numel(T), ...
    'Same polynomial map; cached matrix retains more storage. Setup is separately timed.');
setupSeconds=zeros(1,options.repeats);
for k=1:options.repeats,setupSeconds(k)=timeit(@()mdemat.common.interpolate.barycentricMatrix(x,w,q));end

% The hand loop is only a benchmark oracle, never another public execution
% path. Both run identical kernels, endpoints, shape and number of steps.
problem=struct('Mass',speye(24),'Linear',-spdiags((1:24)',0,24,24),'Method',"be");
initial=randn(24,3);steps=32;dt=1/steps;
reference=@()bareLoop(problem,initial,steps,dt);
candidate=@()mdemat.common.ode.solve(problem,initial,[0,1],dt=dt);
addCase('native multicolumn driver overhead',reference,candidate,numel(initial),numel(initial), ...
    'Same step kernel and accepted grid; reports/validation/lifecycle cost is retained, not called a kernel speedup.');
report=struct('Schema','MdeMat.solverProcessBenchmark','Version',1, ...
    'MatlabVersion',version,'Release',version('-release'), ...
    'CreatedUTC',char(datetime('now',TimeZone='UTC')),'Cases',cases, ...
    'InterpolationMatrixSetupSeconds',setupSeconds,'Repeats',options.repeats, ...
    'MemoryScope','Explicit retained numeric entries only; not allocator peak or native scratch.', ...
    'Interpretation','Paired native timeit samples; setup/apply and driver/kernel remain separate.');
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
    function addCase(name,ref,actual,refEntries,actualEntries,scope)
        a=ref();b=actual();difference=norm(a(:)-b(:));
        scale=max(norm(a(:)),realmin);
        assert(difference<=5e-12*scale,'mdemat:benchmark:NumericalMismatch','Paired actions differ numerically.');
        tr=zeros(1,options.repeats);ta=tr;
        for j=1:options.repeats
            if mod(j,2),tr(j)=timeit(ref);ta(j)=timeit(actual);
            else,ta(j)=timeit(actual);tr(j)=timeit(ref);end
        end
        cases(end+1)=struct('Name',name,'ReferenceSeconds',tr,'CandidateSeconds',ta, ...
            'DifferenceNorm',difference,'ReferenceRetainedEntries',refEntries, ...
            'CandidateRetainedEntries',actualEntries,'Scope',scope);
    end
end

function value=bareLoop(problem,value,steps,dt)
work=[];
for j=1:steps
    [value,work]=mdemat.common.ode.step(problem,value,[(j-1)*dt,j*dt],work);
end
end
