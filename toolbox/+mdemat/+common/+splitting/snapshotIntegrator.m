function record=snapshotIntegrator(integrator)
%SNAPSHOTINTEGRATOR Numeric composition record, without executing saved code.
%   Workspace factors retain accepted macro clocks and leaf histories.
%   Candidate-only factors save their mathematical configuration; execution
%   continuation separately owns accepted state and per-factor method memory.
if ~isa(integrator,'mdemat.common.splitting.SeparableIntegrator')
    error('mdemat:ode:UnsupportedCheckpoint','Use the actual composition owner.');
end
factors=cell(size(integrator.Factors));
for k=1:numel(factors)
    factor=integrator.Factors{k};
    if ismethod(factor,'composeCandidate')
        factors{k}=mdemat.common.splitting.snapshotIntegrator(factor);
    elseif isobject(factor)&&isprop(factor,'MLhs')&&isprop(factor,'U0')
        factors{k}=factor.snapshot();
    elseif isobject(factor)&&ismethod(factor,'configuration')
        factors{k}=struct('format','mdemat.flowFactor','schemaVersion',1, ...
            'kind','ordinary','configuration',factor.configuration());
    else
        error('mdemat:ode:UnsupportedCheckpoint', ...
            'Function subflows and resources require explicit execution capture and caller model identity.');
    end
end
if isempty(integrator.Time)
    record=struct('format','mdemat.flowComposition','schemaVersion',1, ...
        'algorithm',integrator.methodIdentity(),'factors',{factors});
else
    time=integrator.Time;mdemat.common.execution.validateTimeValue(time);
    if time.Next~=time.Now
        error('mdemat:ode:InvalidCheckpoint','Capture a composition only at a completed macro boundary.');
    end
    record=struct('format','mdemat.odeWorkspace','schemaVersion',3,'phase','completed-step', ...
        'method',class(integrator),'algorithm',integrator.methodIdentity(),'time',time, ...
        'acceptedStepSizes',integrator.AcceptedStepSizes,'nSteps',0,'nStages',0, ...
        'history',[],'massLhs',[],'massRhs',[],'coefficients',struct(), ...
        'settings',struct(),'linearSolvers',struct(),'factors',{factors});
    for k=1:numel(factors)
        if ~isequal(integrator.Factors{k}.Time,time)
            error('mdemat:ode:InvalidCheckpoint','Factor and macro accepted clocks differ.');
        end
    end
end
if ~plain(record)
    error('mdemat:ode:UnsupportedCheckpoint','A composition snapshot may contain only plain numeric/text values.');
end
end
function yes=plain(value)
if isnumeric(value)||islogical(value)||ischar(value)||isstring(value),yes=true;
elseif iscell(value),yes=all(cellfun(@plain,value),'all');
elseif isstruct(value),yes=all(cellfun(@plain,struct2cell(value)),'all');
else,yes=false;end
end
