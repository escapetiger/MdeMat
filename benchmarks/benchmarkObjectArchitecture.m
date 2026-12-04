function report=benchmarkObjectArchitecture(options)
%BENCHMARKOBJECTARCHITECTURE Equal-math construction/ownership/cache measurements.
% Native timeit estimates, not a language-paradigm or whole-project speed claim.
arguments
    options.outputFile (1,1) string = ""
    options.repeats (1,1) double {mustBeInteger,mustBePositive} = 3
end
before=rng;guard=onCleanup(@()rng(before));rng(1017,'twister');
cases=struct('Name',{},'ReferenceSeconds',{},'ObjectSeconds',{},'RelativeDifference',{},'Scope',{});
p=struct('Mass',speye(24),'Linear',-spdiags((1:24)',0,24,24),'Method',"be");
u=randn(24,3);h=1/32;
addCase('one-shot BE construction vs retained advance',@()bare(p,u,h),@()objectSteps(p,u,h), ...
    'The one-shot entry constructs an actual BE method per step and passes numeric work; the owner constructs once and commits 32 identical steps. Construction, validation and accepted ownership are explicit different scopes.');
addCase('owned advance vs complete observed-capable solve',@()objectSteps(p,u,h),@()objectSolve(p,u,h), ...
    'Same solver/steps; complete execution retains validation/report/continuation scheduling; no observer or IO.');
A=randn(192,64);B=randn(192,16);ls=mdemat.common.linalg.LeastSquaresSolver(A);
addCase('fresh QR vs retained QR multi RHS',@()freshQr(A,B),@()ls.solve(B), ...
    'Same unweighted tall least squares; retained QR application excludes setup and stores extra operator/factor arrays.');
x=cos((0:31)'*pi/31);q=linspace(-1,1,2000)';Y=[x.^4,1i*x.^3];
interpolator=mdemat.common.interpolate.BarycentricInterpolator(x);interpolator.prepare(q);
addCase('direct barycentric vs retained query map',@()interpolator.evaluate(Y,q),@()interpolator.evaluate(Y), ...
    'Same polynomial map; retained q-by-n real matrix excludes setup and consumes additional storage.');
setup=struct('QrSeconds',samples(@()mdemat.common.linalg.LeastSquaresSolver(A)), ...
    'InterpolationMapSeconds',samples(@()makeMap(x,q)));
profile clear;profile on;
objectSolve(p,u,h);ls.solve(B);interpolator.evaluate(Y);
profile off;data=profile('info');
report=struct('Schema','MdeMat.objectArchitectureBenchmark','Version',1, ...
    'Release',version('-release'),'Computer',computer,'Cases',cases,'Setup',setup, ...
    'Repeats',options.repeats,'Profile',{data.FunctionTable}, ...
    'MemoryScope','Explicit QR/map storage only; no native allocator peak measured.', ...
    'Limits','Construction/ownership and setup/application scopes differ explicitly. Workload timings do not establish programming-paradigm causality or total solver speedup.');
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
    function addCase(name,reference,actual,scope)
        a=reference();b=actual();difference=norm(a(:)-b(:))/max(norm(a(:)),realmin);
        assert(difference<5e-12,'mdemat:benchmark:NumericalMismatch','Equal-math paths differ.');
        tr=zeros(1,options.repeats);to=tr;
        for k=1:options.repeats
            if mod(k,2),tr(k)=timeit(reference);to(k)=timeit(actual);
            else,to(k)=timeit(actual);tr(k)=timeit(reference);end
        end
        cases(end+1)=struct('Name',name,'ReferenceSeconds',tr,'ObjectSeconds',to, ...
            'RelativeDifference',difference,'Scope',scope);
    end
    function values=samples(action)
        values=zeros(1,options.repeats);
        for k=1:options.repeats,values(k)=timeit(action);end
    end
end
function u=bare(p,u,h)
work=[];
for j=1:32,[u,work]=mdemat.common.ode.step(p,u,[(j-1)*h,j*h],work);end
end
function u=objectSteps(p,u,h)
s=mdemat.common.ode.createIntegrator("be");s.initialize(p,u,0);
for j=1:32,u=s.advance(j*h);end
end
function u=objectSolve(p,u,h)
s=mdemat.common.ode.createIntegrator("be");u=s.solve(p,u,[0,1],dt=h);
end
function u=freshQr(A,B)
s=mdemat.common.linalg.LeastSquaresSolver(A);u=s.solve(B);
end
function p=makeMap(x,q)
p=mdemat.common.interpolate.BarycentricInterpolator(x);p.prepare(q);
end
