function report=benchmarkFormContractions(options)
%BENCHMARKFORMCONTRACTIONS Same public forms and actual local stage workload.
%   This file also runs on the pre-optimization source. Mathematical oracles
%   precede warm-up/timing; no hardware-dependent speed threshold is imposed.
%   Local fixed-call batches and public TIMEIT samples are retained in full.
%   No peak allocation is claimed.
arguments
    options.repetitions (1,1) double {mustBeInteger,mustBePositive} = 3
    options.batchSize (1,1) double {mustBeInteger,mustBePositive} = 64
    options.outputFile (1,1) string = ""
end
stream=RandStream('mt19937ar','Seed',711);
mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1],[1,1]);
test=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("quadrilateral",3));
trial=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("quadrilateral",4));
form=mdematbenchmark.FormContraction(test,trial);local=struct([]);
for n=[1,3,9]
    nq=64;T=randn(stream,16,n,nq)+.1i*randn(stream,16,n,nq);
    U=randn(stream,25,n,nq)+.2i*randn(stream,25,n,nq);
    C=randn(stream,n,n,nq)+.3i*randn(stream,n,n,nq);w=cos(1:nq)/nq;
    expected=zeros(16,25);
    for q=1:nq
        for a=1:n
            for b=1:n
                expected=expected+(conj(T(:,a,q))*U(:,b,q).')*(.37*w(q)*C(a,b,q));
            end
        end
    end
    actual=form.contract(T,U,C,w);relative=norm(actual-expected,'fro')/max(1,norm(expected,'fro'));
    assert(relative<3e-14,'mdemat:benchmark:FormPairing','The actual contraction differs from its signed complex component oracle.');
    callback=@()form.contract(T,U,C,w);callback();raw=zeros(options.repetitions,1);
    for repetition=1:options.repetitions
        timer=tic;
        for batch=1:options.batchSize,result=callback();end %#ok<NASGU>
        raw(repetition)=toc(timer)/options.batchSize;
    end
    entry=struct('Components',n,'TestDofs',16,'TrialDofs',25,'QuadraturePoints',nq, ...
        'Complex',true,'SignedWeights',true,'BatchSize',options.batchSize,'RawSeconds',raw, ...
        'MedianSeconds',median(raw),'RelativeOracleError',relative);
    if isempty(local),local=entry;else,local(end+1)=entry;end %#ok<AGROW>
end
public=struct([]);
for type=["quadrilateral","triangle"]
    mesh=mdemat.common.geometry.boxMesh([0,1,0,1],[4,4],type=meshKind(type));
    space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement(type,3));
    mass=mdemat.common.fem.MassForm(space,coefficient=1+.3i);
    stiffness=mdemat.common.fem.StiffnessForm(space,coefficient=[2,.1;.1,3]);
    M=mass.assemble();K=stiffness.assemble();
    one=mdemat.common.fem.interpolateField(space,1);
    x=mdemat.common.fem.interpolateField(space,@(X)X(1,:,:));
    massError=abs(one'*M*one-(1+.3i));stiffnessError=abs(x'*K*x-2);
    assert(massError<2e-11&&stiffnessError<2e-10,'mdemat:benchmark:FormAssembly','Public form assembly failed its independent integral oracle.');
    callbacks={@()mass.assemble(),@()stiffness.assemble()};names=["MassAssembly","StiffnessAssembly"];
    for k=1:numel(callbacks),callbacks{k}();end
    raw=zeros(options.repetitions,2);
    for repetition=1:options.repetitions
        selected=1:2;if mod(repetition,2)==0,selected=fliplr(selected);end
        for k=selected,raw(repetition,k)=timeit(callbacks{k},1);end
    end
    entry=struct('CellType',type,'Degree',3,'Cells',space.NMeshElements, ...
        'LocalDofs',space.NLocalDofs,'GlobalDofs',space.NGlobalDofs,'Names',names, ...
        'RawSeconds',raw,'MedianSeconds',median(raw,1),'MassIntegralError',massError, ...
        'StiffnessIntegralError',stiffnessError);
    if isempty(public),public=entry;else,public(end+1)=entry;end %#ok<AGROW>
end
report=struct('Schema','MdeMat.formContractionBenchmark','Version',1,'Completed',true, ...
    'Release',version('-release'),'Repetitions',options.repetitions,'LocalContractions',local, ...
    'PublicForms',public,'PeakMemoryMeasured',false,'TimingAssertion',false, ...
    'Scope',"Local stages use warmed fixed-call wall batches with all raw per-call times retained. Public stages use independent timeit(callback,1) estimates with alternating operation order and all estimates retained; each callback includes complete sparse assembly through real Element/form stages. Input generation, independent oracles and the explicit warm-up are outside timing. The identical helper runs on before/after source. No test helper or timing acceptance threshold is used.");
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
end

function kind=meshKind(type)
if type=="quadrilateral",kind="structured";else,kind="unstructured";end
end
