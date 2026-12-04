function policy = configureTimeStep(config,space,integrator,method,coefficient)
%CONFIGURETIMESTEP Apply the equation owner's explicit-step/CFL policy.
if isempty(config.dt)
    scale=mdemat.custom.dg.timeStepScale(space,config.xBasisOrder-1,method,coefficient);
    rate=scale.Rate;formula=scale.Formula;
    if rate==0,step=integrator.Time.Final-integrator.Time.Now;
    else,step=config.cfl/rate;end
else
    step=config.dt;rate=NaN;formula='explicit dt';
end
if ~isnumeric(step) || ~isscalar(step) || ~isreal(step) || ~isfinite(step) || step<=0
    error('mdemat:solver:TimeStepPolicy','The equation time scale must define a finite positive increment.');
end
integrator.setTimeStep(dt=step);
policy=struct('Formula',formula,'RequestedIncrement',step, ...
    'AcceptedCandidateIncrement',integrator.StepSize,'Rate',rate, ...
    'Cfl',config.cfl,'StabilityCertified',false);
end
