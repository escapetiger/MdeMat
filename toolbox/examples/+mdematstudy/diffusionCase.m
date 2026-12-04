function [record,report]=diffusionCase(item,index)
%DIFFUSIONCASE One rho*u_t-div(K grad u)+c*u=s unit-box study sample.
% All traces use one exp(-t) field. Strong H1 Dirichlet data include g_t=-u.
arguments
    item (1,1) struct
    index (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive}
end
[space,field,boundary]=mdematstudy.boxCase(item);
validateattributes(item.FinalTime,{'double'},{'real','finite','scalar','positive'});
validateattributes(item.Dt,{'double'},{'real','finite','scalar','positive'});
timeMethod=string(item.TimeMethod);mustBeMember(timeMethod,["be","sdirk3"]);
if timeMethod=="be",integrator=mdemat.common.ode.BeIntegrator();
else,integrator=mdemat.common.ode.Sdirk3Integrator();end
args=struct('density',field.Density,'reaction',field.Reaction,'sourceTime',field.DiffusionSource, ...
    'boundaryType',boundary.Type,'dirichletFacets',boundary.Dirichlet, ...
    'neumannFacets',boundary.Neumann,'robinFacets',boundary.Robin,'robinCoefficient',1);
if boundary.Type~="periodic"
    if ~isempty(boundary.Dirichlet)
        args.dirichletTime=field.Value;args.dirichletTimeDerivative=@(t,X)-field.Value(t,X);
    end
    if ~isempty(boundary.Neumann),args.neumannTime=field.NormalFlux;end
    if ~isempty(boundary.Robin),args.robinTime=@(t,X)field.NormalFlux(t,X)+field.Value(t,X);end
end
values=namedargs2cell(args);
problem=mdemat.application.parabolic.reactionDiffusionProblem(field.K,@(X)field.Value(0,X),values{:});
[observer,live]=mdematstudy.caseObserver(item,space,field.Value);
try
    [solution,report]=mdemat.application.parabolic.solveReactionDiffusion(problem,space,item.FinalTime, ...
        dt=item.Dt,integrator=integrator,quadratureDegree=2*item.Degree+6,observer=observer);
catch failure
    if ~isempty(live),live.close();end
    rethrow(failure);
end
record=mdematstudy.sampleBoxCase(space,solution.U,solution.Time,item.Dt,item,index,field.Value);
end
