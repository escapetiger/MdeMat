function [final, report, history] = integrateLinear(initial, integrator, options)
%INTEGRATELINEAR Advance an explicitly assembled coefficient-space system.
%   Solves d(M*U)/dt=L*U+S with a structured constrained workspace.
%   Semi-Lagrangian transport is explicitly declared by the numerical record
%   returned by custom.sldg.transferEquation; raw two-time mass callbacks are
%   rejected. The SL owner retains the [boundary,transfer] construction.
%   The workspace is reset and used in place; outputs retain numeric data only.
%   Spatial sampling, mathematical assessment, visualization and files belong
%   to the caller. History is optional and stores flattened coefficient columns.
%   callback(event), when supplied, receives plain initialized/accepted events
%   with phase, time, step and finalTime. Initialization follows checkpoint
%   restoration; accepted events follow advance. No observer is created here.
arguments
    initial {mustBeNumeric, mustBeFinite, mustBeNonempty}
    integrator mdemat.common.dae.structured.ConstrainedIntegrator
    options.dt (1, 1) double {mustBeFinite, mustBePositive}
    options.mass = []
    options.linear = []
    options.source = []
    options.storeHistory (1, 1) logical = false
    options.maxSteps (1, 1) double {mustBeNonnegative} = Inf
    options.checkpoint (1, 1) struct = struct()
    options.callback = []
    options.observer = []
end
assert(isempty(options.callback) || isa(options.callback, 'function_handle') && ...
    isscalar(options.callback), 'mdemat:ode:InvalidCallback', ...
    'callback must be empty or a scalar function handle.');
assert(isempty(options.observer)||isa(options.observer,'function_handle')&&isscalar(options.observer), ...
    'mdemat:ode:InvalidCallback','observer must be empty or a scalar function handle.');
validateStepLimit(options.maxSteps);
initialShape = size(initial);
values = initial(:);
resuming = ~isempty(fieldnames(options.checkpoint));
if resuming
    [values,integrator]=restore(integrator,options.checkpoint,initialShape);
else
    integrator.reset();
end
initialTime=integrator.Time.Now;stepSizes=zeros(0,1);
% The structured method owns its numerical clock; evolve is
% the only lifecycle driver and verifies that one delegated commit occurs.
stepper=struct('Propose',@propose,'Advance',@advance, ...
    'DelegatedClock',@(~)integrator.Time.Now,'Mutable',true);
sample=[];
if ~isempty(options.observer),sample=@(~,value,~)reshape(value,initialShape);end
[values,execution]=mdemat.common.execution.evolve([],values, ...
    [initialTime,integrator.Time.Final],stepper,stepSize=options.dt, ...
    schedule="owner",maxAcceptedSteps=options.maxSteps, ...
    history=options.storeHistory,observer=@notify,sample=sample);
final=reshape(values,initialShape);
if options.storeHistory
    times=execution.History.Time;
    coefficients=cat(2,execution.History.State{:});
else
    times=initialTime;coefficients=[];
end
if nargout<2,return;end
report=struct('FinalTime',integrator.Time.Now,'Steps',numel(stepSizes), ...
    'StepSizes',stepSizes,'Seconds',execution.Seconds,'Integrator',string(class(integrator)), ...
    'Completed',integrator.IsFinished,'Resumed',resuming, ...
    'Checkpoint',capture(integrator,values,initialShape));
history=struct('Time',times,'Coefficients',coefficients, ...
    'CoefficientShape',initialShape,'Stored',options.storeHistory);

    function endpoint=propose(~,~,~,~)
        integrator.setTimeStep(dt=options.dt);endpoint=integrator.Time.Next;
    end
    function [candidate,work,info]=advance(~,current,~,work)
        integrator.update(current);
        candidate=integrator.step(M=options.mass,L=options.linear,S=options.source);
        if numel(candidate)~=numel(initial)||any(~isfinite(candidate(:)))
            error('mdemat:ode:InvalidEvolution','Every accepted value must preserve finite coefficient axes.');
        end
        stepSizes(end+1,1)=integrator.StepSize;
        integrator.advance();info=struct('Accepted',true);
    end
    function notify(event,payload)
        if ~isempty(options.observer),options.observer(event,payload);end
        if isempty(options.callback),return;end
        if strcmp(event.Kind,'prepared')
            phase='initialized';
        elseif strcmp(event.Kind,'accepted')
            phase='accepted';
        else
            return;
        end
        options.callback(struct('phase',phase,'time',event.Time, ...
            'step',event.Index,'finalTime',integrator.Time.Final));
    end
end

function record = capture(integrator, values, shape)
record = struct('Type', "mdemat.completedOdeStep", 'Version', 1, ...
    'Integrator', string(class(integrator)), 'Phase', "completed-step", ...
    'State', values, 'CoefficientShape', shape, ...
    'IntegratorState',integrator.snapshot());
end

function [values, integrator] = restore(template, record, shape)
required = {'Type'; 'Version'; 'Integrator'; 'Phase'; 'State'; ...
    'CoefficientShape'; 'IntegratorState'};
if ~isequal(sort(fieldnames(record)), sort(required)) || ...
        ~isequal(record.Type, "mdemat.completedOdeStep") || record.Version ~= 1 || ...
        ~isequal(record.Phase, "completed-step") || ...
        ~isequal(canonicalClass(record.Integrator), string(class(template))) || ...
        ~isequal(record.CoefficientShape, shape) || ~isnumeric(record.State) || ...
        numel(record.State) ~= prod(shape) || any(~isfinite(record.State(:)))
    error('mdemat:ode:InvalidCheckpoint', 'Checkpoint schema, phase, method or coefficient shape differs.');
end
saved=record.IntegratorState;
if isfield(saved,'time'),time=saved.time;
elseif isfield(saved,'timeline'),time=struct('Initial',0,'Final',saved.timeline.Final);
else,error('mdemat:ode:InvalidCheckpoint','A completed workspace clock is required.');end
if time.Initial~=template.Time.Initial||time.Final~=template.Time.Final
    error('mdemat:ode:InvalidCheckpoint','Checkpoint horizon differs from the supplied workspace.');
end
integrator=template;integrator.restore(saved);
values=record.State(:);
end

function name=canonicalClass(name)
% Import old class identity as data, never execute the saved class string.
if ~(ischar(name)||isstring(name)),return;end
name=string(name);catalog=mdemat.common.dae.structured.methodCatalog();
for prefix=["mdemat.common.ode.","mdemat.common.dae."]
    if startsWith(name,prefix)
        method=extractAfter(name,prefix);
        if ismember(method,[catalog.ClassName]),name="mdemat.common.dae.structured."+method;end
    end
end
end
