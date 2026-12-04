function report=benchmarkCommonAcceleration(options)
%BENCHMARKCOMMONACCELERATION Same-public-API scatter and direct-solve costs.
% Numeric oracles and input construction precede timing. The identical file
% can run against the saved baseline without optional native accelerators.
arguments
    options.repetitions (1,1) double {mustBeInteger,mustBeFinite,mustBeGreaterThanOrEqual(options.repetitions,3)} = 3
    options.outputFile (1,1) string = ""
end
cases={scatterMatrixCase(),scatterVectorCase(),directDenseCase(false), ...
    directDenseCase(true),directSparseCase(),directColdCase()};
raw=zeros(options.repetitions,numel(cases));
for k=1:numel(cases),cases{k}.Action();end
for repetition=1:options.repetitions
    order=1:numel(cases);if mod(repetition,2)==0,order=fliplr(order);end
    for index=order,raw(repetition,index)=timeit(cases{index}.Action);end
end
records=struct('Name',{},'Phase',{},'Inputs',{},'NumericalValidation',{}, ...
    'SetupSeconds',{},'MemoryModel',{},'Scope',{});
for k=1:numel(cases),records(k)=rmfield(cases{k},'Action');end
report=struct('Schema','MdeMat.commonAccelerationBenchmark','Version',1, ...
    'Release',version('-release'),'Computer',computer,'Passed',true, ...
    'Cases',records,'RawSeconds',raw,'MedianSeconds',median(raw,1), ...
    'Repetitions',options.repetitions,'PeakMemoryMeasured',false, ...
    'TimingAssertions',false,'Scope', ...
    'Complete public operations with original numerical checks; prepared solves exclude owned factorization. Memory entries describe explicit arrays, not allocator/process peak.');
if strlength(options.outputFile)>0
    writeBuildEvidence(options.outputFile,report);
end
end

function item=scatterMatrixCase()
started=tic;resolution=[64,48];
space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1,0,1],resolution), ...
    mdemat.common.fem.orthotopeExpansion(2,3,pattern="P"));
n=space.NLocalDofs;cells=space.NMeshElements;
base=reshape(sin(1:n*n)+1i*cos(1:n*n),n,n);
scale=1+sin((1:cells)/19);values=base.*reshape(scale,1,1,[]);
block=mdemat.common.fem.localMatrixBlock(space,space,values);
expected=kron(spdiags(scale(:),0,cells,cells),sparse(base));
action=@()mdemat.common.fem.scatterMatrix(space,space,block);actual=action();
relative=norm(actual-expected,1)/max(1,norm(expected,1));assert(relative<2e-14);
entries=n*n*cells;
item=record('complex-dg-scatter-matrix','application', ...
    struct('Resolution',resolution,'LocalDofs',n,'Cells',cells,'Triplets',entries), ...
    struct('RelativeDifference',relative,'Nnz',nnz(actual)),toc(started), ...
    struct('IndexArraysBytes',16*entries,'ValuesBytes',16*entries, ...
    'MixedComplexCooTableBytes',48*entries,'PeakMeasured',false), ...
    'Complete scatterMatrix binding/selection/value checks and native sparse construction. The scalar cell coefficient gives an independent block-Kronecker oracle.',action);
end

function item=scatterVectorCase()
started=tic;resolution=[64,48];fields=12;
space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1,0,1],resolution), ...
    mdemat.common.fem.orthotopeExpansion(2,3,pattern="P"));
n=space.NLocalDofs;cells=space.NMeshElements;
values=reshape(sin((1:n*cells*fields)/23)+1i*cos((1:n*cells*fields)/17),n,cells,fields);
block=mdemat.common.fem.localLoadBlock(space,values);
action=@()mdemat.common.fem.scatterVector(space,block);actual=action();
expected=reshape(values,n*cells,fields);assert(isequal(full(actual),expected));
entries=n*cells*fields;
item=record('complex-dg-scatter-loads','application', ...
    struct('Resolution',resolution,'LocalDofs',n,'Cells',cells,'Fields',fields,'Triplets',entries), ...
    struct('LiteralFieldLayoutExactlyEqual',true,'Nnz',nnz(actual)),toc(started), ...
    struct('IndexArraysBytes',16*entries,'ValuesBytes',16*entries, ...
    'MixedComplexCooTableBytes',48*entries,'PeakMeasured',false), ...
    'Complete scatterVector operation. Independent DG cell/field order gives the literal reshaped coefficient array.',action);
end

function item=directDenseCase(multiple)
started=tic;n=256;fields=24;G=sin((1:n).'+(1:n)/31);
A=eye(n)+G'*G/n;B=cos((1:n).'/7+(1:fields)/11);
solver=mdemat.common.linalg.DirectSolver(tol=1e-11);solver.setLhs(A);solver.precompute();
if multiple
    action=@()solver.solve(b=B);expected=A\B;name='dense-direct-multiple-rhs';
    scope='Prepared complete solve of all RHS columns, including true residual reports; matrix/factor preparation excluded.';
    workspace=struct('ConservativeResidualBatchLimit',8*1024^2,'ResidualDataLayout','Full dense multi-RHS');
else
    action=@()repeatRhs(solver,B);expected=A\B(:,end);name='dense-direct-repeated-rhs';
    scope='One owned factorization, then 24 complete scalar-RHS solve calls with their original diagnostics; final result checked independently.';
    workspace=struct('ConservativeResidualColumnTemporaryBytes',64*n,'ResidualDataLayout','One RHS at a time');
end
actual=action();relative=norm(actual-expected,'fro')/max(1,norm(expected,'fro'));assert(relative<2e-13);
item=record(name,'prepared-application',struct('Size',n,'Fields',fields,'Sparse',false), ...
    struct('RelativeDifference',relative,'Converged',solver.Report.converged),toc(started), ...
    struct('DenseOperatorBytes',8*n*n,'CandidateAndRhsBytes',16*n*fields, ...
    'ResidualWorkspace',workspace,'PeakMeasured',false),scope,action);
end

function item=directSparseCase()
started=tic;n=2048;fields=48;A=spdiags([-ones(n,1),4*ones(n,1),-ones(n,1)],-1:1,n,n);
B=sin((1:n).'/19+(1:fields)/7)+1i*cos((1:n).'/29+(1:fields)/11);
solver=mdemat.common.linalg.DirectSolver(tol=1e-11);solver.setLhs(A);solver.precompute();
action=@()solver.solve(b=B);expected=A\B;actual=action();
relative=norm(actual-expected,'fro')/max(1,norm(expected,'fro'));assert(relative<2e-13);
item=record('sparse-direct-complex-multiple-rhs','prepared-application', ...
    struct('Size',n,'Fields',fields,'Sparse',true), ...
    struct('RelativeDifference',relative,'Converged',solver.Report.converged),toc(started), ...
    struct('CandidateAndRhsBytes',32*n*fields,'ConservativeResidualColumnTemporaryBytes',64*n,'PeakMeasured',false), ...
    'Complete prepared sparse solve and independent per-column true residual acceptance on every complex RHS; no dense residual batch is retained.',action);
end

function item=directColdCase()
started=tic;n=256;G=sin((1:n).'+(1:n)/31);A=eye(n)+G'*G/n;B=cos((1:n).'/7);
action=@()coldSolve(A,B);actual=action();expected=A\B;
relative=norm(actual-expected)/norm(expected);assert(relative<2e-13);
item=record('dense-direct-cold-factor-and-solve','cold-preparation-and-application', ...
    struct('Size',n,'Fields',1,'Sparse',false),struct('RelativeDifference',relative),toc(started), ...
    struct('DenseOperatorBytes',8*n*n,'PeakMeasured',false), ...
    'Constructor, binding, native factorization, operator-norm preparation, solve and true residual reports are all timed.',action);
end

function value=repeatRhs(solver,B)
for field=1:size(B,2),value=solver.solve(b=B(:,field));end
end

function value=coldSolve(A,B)
solver=mdemat.common.linalg.DirectSolver(tol=1e-11);value=solver.solve(A=A,b=B);
end

function item=record(name,phase,inputs,validation,setup,memory,scope,action)
item=struct('Name',name,'Phase',phase,'Inputs',inputs,'NumericalValidation',validation, ...
    'SetupSeconds',setup,'MemoryModel',memory,'Scope',scope,'Action',action);
end
