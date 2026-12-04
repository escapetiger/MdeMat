function [final,report,continuation]=solve(problem,initial,initialDerivative,interval,options)
%SOLVE R(t,y,ydot)=0 with explicit initial consistency and accepted steps.
% A user residual is not a certification of DAE index or hidden constraints.
arguments
    problem (1,1) struct
    initial {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
    initialDerivative {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
    interval (1,2) double {mustBeReal,mustBeFinite}
    options.dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.method (1,1) string = ""
    options.continuation (1,1) struct = struct()
    options.maxAcceptedSteps (1,1) double = Inf
    options.observer = []
    options.sample = []
    options.assess = []
    options.stop = []
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
    options.checkpoint = []
    options.modelIdentity (1,1) struct = struct()
    options.history (1,1) logical = false
    options.maxHistory (1,1) double = Inf
    options.onFailure (1,1) string = "throw"
    options.onOutputFailure (1,1) string = "throw"
end
if strlength(options.method)>0,problem.Method=options.method;end
name="be";if isfield(problem,'Method'),name=problem.Method;end
tableau=struct();if isfield(problem,'Tableau'),tableau=problem.Tableau;end
integrator=mdemat.common.dae.createIntegrator(name,tableau=tableau);
args=namedargs2cell(options);
[final,report,continuation]=integrator.solve(problem,initial,initialDerivative,interval,args{:});
end
