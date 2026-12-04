function [state, result] = evolveScheme(scheme,state,options)
%EVOLVESCHEME Accepted-only bridge to the common numerical running process.
%   preStep owns its CFL proposal; step/postStep commit its delegated
%   integrator clock exactly once. Numerical candidate failures synchronously
%   restore the declared State/method workspace; accepted notifications and
%   external callback side effects are not rolled back.
arguments
    scheme
    state
    options.resume (1,1) logical = false
    options.reset (1,1) logical = true
    options.maxSteps (1,1) double = Inf
    options.observe = []
    options.callback = []
    options.onPrepared = []
    options.onAccepted = []
    options.timer = []
    options.tracker = []
    options.bindTime (1,1) logical = false
end
if options.reset&&~options.resume,scheme.TDisc.reset();end
phase('Initialization');
state=timed('Initialization',@initializeOwner);
state.bindTimeSource(@()scheme.TDisc.Time.Now);
if ~isempty(options.tracker)&&options.bindTime
    options.tracker.bindTime(scheme.TDisc.Time.Now,scheme.TDisc.Time.Final);
end
workspaceState=state;times=scheme.TDisc.Time.Now;observations={};
previousTime=[];previousCount=[];acceptedWorkspace=[];
stepper=struct('Propose',@propose,'Advance',@advance,'Finish',@finish, ...
    'DelegatedClock',@(~)scheme.TDisc.Time.Now,'Mutable',true);
[state,execution]=mdemat.common.execution.evolve([],state, ...
    [scheme.TDisc.Time.Now,scheme.TDisc.Time.Final],stepper, ...
    stepSize=1,schedule="owner",maxAcceptedSteps=options.maxSteps,observer=@notify);
result=struct('Times',times,'Observations',{observations},'Execution',execution);

    function value=initializeOwner()
        if options.resume,value=scheme.prepare(state);
        else,value=scheme.initialize(state);end
    end
    function endpoint=propose(~,~,time,~)
        previousTime=time;previousCount=scheme.TDisc.Time.Count;
        acceptedWorkspace=scheme.captureAcceptedStep(workspaceState);
        try
            phase('PreStep');workspaceState=scheme.preStep(workspaceState);
            endpoint=scheme.TDisc.Time.Next;
        catch failure
            scheme.restoreAcceptedStep(workspaceState,acceptedWorkspace);rethrow(failure);
        end
    end
    function [value,work,info]=advance(~,~,~,work)
        target=scheme.TDisc.Time.Next;
        try
            phase('Integration');workspaceState=timed('Integration',@()scheme.step(workspaceState));
            phase('PostStep');workspaceState=scheme.postStep(workspaceState);
            scheme.validateAcceptedStep(workspaceState);
            if scheme.TDisc.Time.Now~=target||scheme.TDisc.Time.Count~=previousCount+1
                error('mdemat:execution:OwnerCommit','A controlled step must commit its prepared endpoint exactly once.');
            end
        catch failure
            scheme.restoreAcceptedStep(workspaceState,acceptedWorkspace);rethrow(failure);
        end
        workspaceState.bindTimeSource(@()scheme.TDisc.Time.Now);
        value=workspaceState;info=struct('Accepted',true);
    end
    function [value,inner]=finish(~,value,~,inner)
        phase('Finalization');value=scheme.finalize(value);workspaceState=value;
    end
    function notify(event,~)
        switch event.Kind
            case 'prepared'
                if ~isempty(options.onPrepared),options.onPrepared(workspaceState);end
                publish('initialized',event);
            case 'accepted'
                times(end+1)=event.Time;
                if ~isempty(options.tracker),options.tracker.accepted(event.Index,event.Time);end
                if ~isempty(options.onAccepted)
                    event.Interval=[previousTime,event.Time];event.PreviousCount=previousCount;
                    options.onAccepted(workspaceState,event);
                end
                publish('accepted',event);
                control=mdemat.common.execution.currentControl();
                if ~isempty(control)&&control.StopRequested
                    frozen=copy(workspaceState);
                    frozen.bindTimeSource(fixedTimeSource(event.Time));
                    control.replaceSnapshot(frozen,event);
                end
        end
    end
    function publish(kind,event)
        if ~isempty(options.observe),observations{end+1}=options.observe(workspaceState,event.Time);end
        if ~isempty(options.callback)
            options.callback(struct('phase',kind,'time',event.Time,'step',event.Index),workspaceState);
        end
    end
    function phase(name)
        control=mdemat.common.execution.currentControl();
        if ~isempty(control),control.phase(name);end
        if ~isempty(options.tracker),options.tracker.phase(name,strcmp(name,'Initialization'));end
    end
    function output=timed(name,operation)
        if isempty(options.timer),output=operation();return;end
        [~,interval]=options.timer.start(record=name);
        guard=onCleanup(@()options.timer.cancel(interval));
        output=operation();options.timer.stop(interval=interval);clear guard
    end
end

function source=fixedTimeSource(time)
% Capture only the accepted scalar, not the mutable temporal owner/workspace.
source=@()time;
end
