function record=snapshotIntegrator(integrator)
%SNAPSHOTINTEGRATOR Numeric product-mass/augmented workspace, never a residual DAE.
% Format v3 adds exact algorithm identity; v1/v2 remain explicit imports.
if ~isa(integrator,'mdemat.common.dae.structured.ConstrainedIntegrator')
    error('mdemat:ode:UnsupportedCheckpoint','Use the actual mathematical owner codec.');
end
integrator.validateCheckpointBoundary();
time=integrator.Time;mdemat.common.execution.validateTimeValue(time);
if time.Next~=time.Now,error('mdemat:ode:InvalidCheckpoint','Capture only a completed boundary.');end
record=struct('format','mdemat.odeWorkspace','schemaVersion',3,'phase','completed-step', ...
    'method',class(integrator),'algorithm',integrator.methodIdentity(),'time',time, ...
    'acceptedStepSizes',integrator.AcceptedStepSizes,'nSteps',integrator.NSteps, ...
    'nStages',integrator.NStages,'history',{integrator.U0},'massLhs',integrator.MLhs, ...
    'massRhs',{integrator.MRhs},'coefficients',struct(),'settings',struct(), ...
    'linearSolvers',struct(),'factors',{{}});
for name=["alpha","beta","A","b","c","AI","AE","bI","bE"]
    if isprop(integrator,name),record.coefficients.(name)=integrator.(name);end
end
for name=["NonlinearTolerance","NonlinearMaxIterations","Startup"]
    if isprop(integrator,name),record.settings.(name)=integrator.(name);end
end
[record.linearSolvers.main,needsPrototype]=solverSettings(integrator,integrator.Solver);
record.linearSolvers.augment=[];
if isprop(integrator,'AugmentSolver')
    [record.linearSolvers.augment,needsAugment]=solverSettings(integrator,integrator.AugmentSolver);
    needsPrototype=needsPrototype||needsAugment;
end
validateTableau(integrator);
if ~plain(record),error('mdemat:ode:UnsupportedCheckpoint','Only numerical values may enter a method record.');end
catalog=mdemat.common.dae.structured.methodCatalog();
if ismember(string(class(integrator)),"mdemat.common.dae.structured."+[catalog.ClassName])
    if needsPrototype
        % Validate on a disposable, trusted configuration owner. Its runtime
        % actions are rebound from the caller, never read from the record.
        prototype=validationPrototype(integrator);
        mdemat.common.dae.structured.restoreIntegrator(record,prototype=prototype);
    else
        mdemat.common.dae.structured.restoreIntegrator(record);
    end
end
end
function [record,needsPrototype]=solverSettings(owner,solver)
needsPrototype=false;
if iscell(solver)
    record=cell(size(solver));
    for k=1:numel(solver)
        [record{k},needs]=solverSettings(owner,solver{k});needsPrototype=needsPrototype||needs;
    end
elseif isempty(solver)&&isnumeric(solver),record=[];
elseif isstruct(solver)&&isfield(solver,'PendingPolicy')
    [policy,needsPrototype]=mdemat.common.linalg.linearPolicyData(solver.PendingPolicy);
    record=struct('Format','mdemat.stageLinearPolicy','Version',1,'Policy',policy,'Concrete',[]);
else
    policy=owner.policyFor(solver);concrete=[];
    % A built-in automatic selection is disposable: without its matrix,
    % restoration must defer the original policy rather than fix that choice.
    if policy.method~="auto",concrete=mdemat.common.linalg.describeSolver(solver);end
    [policy,needsPrototype]=mdemat.common.linalg.linearPolicyData(policy);
    if ~isempty(concrete),needsPrototype=needsPrototype||concrete.RequiresPrototype;end
    record=struct('Format','mdemat.stageLinearPolicy','Version',1,'Policy',policy,'Concrete',concrete);
end
end
function prototype=validationPrototype(owner)
prototype=mdemat.common.dae.structured.createIntegrator(string(class(owner)), ...
    [owner.Time.Initial,owner.Time.Final],nStages=owner.NStages);
coefficients=struct();
for name=["alpha","beta","A","b","c","AI","AE","bI","bE"]
    if isprop(owner,name),coefficients.(name)=owner.(name);end
end
prototype.configureCoefficients(coefficients);
if isprop(owner,'Startup'),prototype.Startup=owner.Startup;end
% Codecs clone configurations before returning; they never solve or mutate
% the supplied live solvers. Factorizations stay solely with the live owner.
augment=[];if isprop(owner,'AugmentSolver'),augment=owner.AugmentSolver;end
prototype.bindStageSolvers(owner.Solver,augment);
end
function yes=plain(value)
if isnumeric(value),yes=allfinite(value);
elseif islogical(value)||ischar(value)||isstring(value),yes=true;
elseif iscell(value),yes=all(cellfun(@plain,value),'all');
elseif isstruct(value),yes=all(cellfun(@plain,struct2cell(value)),'all');
else,yes=false;end
% Infinite numeric policy limits are intentional, but matrices/histories are
% checked by the exact owner importer; a generic finite-only walk is wrong.
if isnumeric(value),yes=full(~any(isnan(value),'all'));end
end
