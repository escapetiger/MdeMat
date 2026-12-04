function report=benchmarkMethodStages(options)
%BENCHMARKMETHODSTAGES Reproducible preparation/query/stage/metric cost scopes.
%   Same-formula comparisons validate numerics before timing. Setup and
%   cached application are distinct scopes, without timing pass thresholds.
%   No process peak or exclusive allocation measurement is claimed.
arguments
    options.repeats (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 3
    options.outputFile (1,1) string = ""
end
stream=RandStream('mt19937ar','Seed',1809);repetitions=options.repeats;
mesh=mdemat.data.mesh.Grid({linspace(-2,1,33).^3,linspace(.1,2,25).^2});
X=[linspace(-7.9,.9,96);linspace(.02,3.9,96)];
grid=mdemat.common.geometry.GridPointLocator(mesh);
reference=mdemat.common.geometry.locatePoints(mesh,X);actual=grid.locate(X);
assert(isequaln(reference,actual),'mdemat:benchmark:GridQuery','Prepared and one-shot query definitions differ.');
for k=1:numel(actual.Cells)
    assert(norm(mesh.collocate(actual.ReferenceCoordinates(:,k),actual.Cells(k))-X(:,actual.PointIndices(k)),Inf)<2e-14);
end
simplex=makeSimplex();points=simplex.collocate([.25;.25]);
locator=mdemat.common.geometry.SimplexPointLocator(simplex);
answer=locator.locate(points);
assert(isequal(answer.Cells,1:simplex.NElements)&& ...
    max(abs(answer.ReferenceCoordinates-.25),[],'all')<2e-14,'mdemat:benchmark:SimplexQuery','Independent interior reference coordinates differ.');
G=randn(stream,192);metric=eye(192)+G'*G/192;A=randn(stream,192,8);C=chol(metric);
[Q,R]=mdemat.common.linalg.weightedQr(A,metric);[P,S]=preparedQr(A,C);
assert(norm(Q*R-A,'fro')/norm(A,'fro')<2e-14&&norm(Q'*metric*Q-eye(8),'fro')<2e-13);
assert(norm(P*S-Q*R,'fro')/norm(A,'fro')<2e-14&&norm(P'*metric*P-eye(8),'fro')<2e-13);
problem=struct('Linear',-.2*eye(24));initial=randn(stream,24,2);
normal=mdemat.common.ode.Exrk4Integrator();observed=mdematbenchmark.ObservedRk4();
normalValue=evolve(normal);observedValue=evolve(observed);
assert(norm(normalValue-observedValue,'fro')<2e-14&&observed.StageCalls==128, ...
    'mdemat:benchmark:StageDispatch','The diagnostic stage override changed the formula or was bypassed.');
names={'grid-prepare','grid-one-shot','grid-retained-query','simplex-prepare', ...
    'simplex-one-shot','simplex-retained-query','dense-metric-cholesky', ...
    'dense-weighted-qr','prepared-metric-qr-experiment','rk4-base','rk4-observed-stage'};
actions={@()mdemat.common.geometry.GridPointLocator(mesh), ...
    @()mdemat.common.geometry.locatePoints(mesh,X),@()grid.locate(X), ...
    @()mdemat.common.geometry.SimplexPointLocator(simplex), ...
    @()mdemat.common.geometry.locatePoints(simplex,points),@()locator.locate(points), ...
    @()chol(metric),@()mdemat.common.linalg.weightedQr(A,metric),@()preparedQr(A,C), ...
    @()evolve(normal),@()evolve(observed)};
raw=zeros(repetitions,numel(names));
for k=1:repetitions
    order=1:numel(actions);if mod(k,2)==0,order=fliplr(order);end
    for j=order,raw(k,j)=timeit(actions{j});end
end
report=struct('Schema','MdeMat.methodStageBenchmark','Version',1,'Completed',true, ...
    'Release',version('-release'),'Repeats',repetitions,'Names',{names},'RawSeconds',raw, ...
    'MedianSeconds',median(raw,1),'GridQueries',size(X,2),'SimplexCells',simplex.NElements, ...
    'DenseMetricShape',size(metric),'FactorShape',size(A),'OdeSteps',32,'OdeStateShape',size(initial), ...
    'Scope',['Geometry includes complete CSR result creation. Retained queries exclude preparation. ' ...
    'Prepared metric QR measures an isolated cost experiment with preparation excluded; it defines no public cache. ' ...
    'Both ODE paths include initialization and 32 accepted steps; observed stage adds only a counter.'], ...
    'NumericalValidation',struct('GridRecordsEqual',isequaln(reference,actual), ...
        'SimplexReferenceError',max(abs(answer.ReferenceCoordinates-.25),[],'all'), ...
        'WeightedQrRelativeError',norm(Q*R-A,'fro')/norm(A,'fro'), ...
        'WeightedQrOrthonormalError',norm(Q'*metric*Q-eye(8),'fro'), ...
        'PreparedQrRelativeError',norm(P*S-Q*R,'fro')/norm(A,'fro'), ...
        'ObservedRk4Difference',norm(normalValue-observedValue,'fro')), ...
    'PeakMemoryMeasured',false,'TimingAssertion',false);
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
    function value=evolve(method)
        method.initialize(problem,initial,0);
        for i=1:32,method.advance(i*.001);end
        value=method.State;
    end
end
function [Q,R]=preparedQr(A,C)
% Same whitened QR mathematics; C is the explicitly prepared fixed factor.
whitened=C*A;
if any(~isfinite(whitened),'all')||any(any(A~=0,1)&~any(whitened~=0,1))
    error('mdemat:lowrank:UnrepresentableFactorization','The metric-scaled factor is not representable.');
end
[W,R]=qr(whitened,0);Q=C\W;
if any(~isfinite(Q),'all')||any(~isfinite(R),'all')
    error('mdemat:lowrank:UnrepresentableFactorization','The requested QR factors are not representable.');
end
end
function mesh=makeSimplex()
[x,y]=ndgrid(linspace(0,1,9));vertices=[x(:),y(:)];cells=zeros(128,3);row=0;
for j=1:8
    for i=1:8
        a=i+9*(j-1);b=a+1;c=a+9;d=c+1;
        row=row+1;cells(row,:)=[a,b,c];row=row+1;cells(row,:)=[b,d,c];
    end
end
mesh=mdemat.data.mesh.Triangulation(vertices,cells);
end
