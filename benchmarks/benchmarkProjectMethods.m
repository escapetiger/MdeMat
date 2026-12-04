function report=benchmarkProjectMethods(options)
%BENCHMARKPROJECTMETHODS Whole-project method preparation/action/observer scopes.
%   Lifecycle and representation comparisons measure the stated workloads.
%   Timings do not imply language-paradigm or exclusive-allocation claims.
arguments
    options.repeats (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 3
    options.outputFile (1,1) string = ""
end
grid=mdemat.data.mesh.Grid.uniform([0,1],32);x=grid.Vertices{1}(:);field=[x.^4,1i*x.^4];
fd=mdemat.common.fdm.DerivativeOperator(grid,2,widths=5);matrix=fd.matrix();
action=fd.apply(field);expected=12*[x.^2,1i*x.^2];
fdError=norm(action-expected,Inf);fdConsistency=norm(matrix*field-action,Inf);
assert(fdError<3e-10&&fdConsistency<3e-10,'mdemat:benchmark:DerivativeOracle','Finite differences disagree with the exact polynomial.');
space=mdemat.common.fem.Space(grid,mdemat.common.fem.lagrangeElement('interval',1));
form=mdemat.common.fem.MassForm(space);mass=form.assemble();
reference=sparse(space.NGlobalDofs,space.NGlobalDofs);axis=grid.Vertices{1};
for cellId=1:grid.NElements
    ids=space.dofIndices(cellId);reference(ids,ids)=reference(ids,ids)+(axis(cellId+1)-axis(cellId))*[2,1;1,2]/6;
end
u=(1:space.NGlobalDofs).';massError=norm(mass-reference,'fro');
actionError=norm(form.apply([u,1i*u])-reference*[u,1i*u],Inf);
assert(massError<2e-13&&actionError<2e-12,'mdemat:benchmark:MassOracle','P1 mass/action differs from the exact interval formula.');
plain=solveOde(false);observed=solveOde(true);odeError=norm(plain-observed,Inf);
assert(odeError==0,'mdemat:benchmark:MonitorOracle','Observation changed the trajectory.');
names={'fdm-prepare','fdm-retained-matrix-free','fdm-cached-sparse-action', ...
    'fem-one-shot-mass-assemble','fem-retained-mass-assemble','fem-retained-mass-action', ...
    'fem-cached-sparse-action','ode-without-monitor','ode-with-actual-monitor'};
actions={@()prepareDerivative(grid),@()fd.apply(field),@()matrix*field, ...
    @()mdemat.common.fem.assembleMass(space),@()form.assemble(),@()form.apply([u,1i*u]), ...
    @()mass*[u,1i*u],@()solveOde(false),@()solveOde(true)};
raw=zeros(options.repeats,numel(names));
for sample=1:options.repeats
    order=1:numel(names);if mod(sample,2)==0,order=fliplr(order);end
    for k=order,raw(sample,k)=timeit(actions{k});end
end
report=struct('Schema','MdeMat.projectMethodBenchmark','Version',1,'Completed',true, ...
    'Release',version('-release'),'Names',{names},'Repeats',options.repeats, ...
    'RawSeconds',raw,'MedianSeconds',median(raw,1), ...
    'NumericalValidation',struct('DerivativeError',fdError,'DerivativeConsistency',fdConsistency, ...
        'MassError',massError,'MassActionError',actionError,'MonitorTrajectoryDifference',odeError), ...
    'GridCells',grid.NElements,'FdmFields',size(field,2),'FdmWidth',5,'FemDegree',1, ...
    'OdeSteps',10,'MemoryMeasured',false,'TimingAssertion',false, ...
    'Scope',['FDM preparation is separate from retained matrix-free action and already assembled sparse action. ' ...
    'FEM one-shot constructs a concrete MassForm; retained assembly reuses rule preparation, not coefficient samples. ' ...
    'Sparse action excludes assembly/storage. Both ODE paths construct RK4 and run ten identical accepted steps; ' ...
    'the observed path also constructs a real Level-0 monitor with memory sampling disabled. No output or IO.']);
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
end
function method=prepareDerivative(grid)
method=mdemat.common.fdm.DerivativeOperator(grid,2,widths=5);method.prepare();
end
function value=solveOde(observed)
method=mdemat.common.ode.Exrk4Integrator();runtime=struct();
if observed,runtime=mdemat.utils.analyze.ProgressMonitor(struct('Level',0,'MemoryEnabled',false));end
value=method.solve(struct('Linear',-eye(8)),ones(8,2),[0,.1],dt=.01,runtime=runtime);
end
