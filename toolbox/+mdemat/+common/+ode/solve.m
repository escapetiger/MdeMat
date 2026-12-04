function [final,report,continuation]=solve(problem,initial,interval,options)
%SOLVE Ordinary M(t)*u'=f(t,u), through the common accepted-step lifecycle.
% RHS handles have signature f(t,u); source and mass time functions take t.
% No DAE blocks, moving-space transfers, sampling, or physical model are
% inferred. Continuation stores accepted numeric method memory separately.
arguments
    problem (1,1) struct
    initial {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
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
name="exrk4";if isfield(problem,'Method'),name=problem.Method;end
tableau=struct();if isfield(problem,'Tableau'),tableau=problem.Tableau;end
integrator=mdemat.common.ode.createIntegrator(name,tableau=tableau);
args=namedargs2cell(options);
[final,report,continuation]=integrator.solve(problem,initial,interval,args{:});
end
