function [candidate,work,info]=step(problem,accepted,interval,work)
%STEP Residual candidate through a real concrete residual method.
if nargin<4,work=[];end
if numel(interval)~=2||interval(2)<=interval(1),error('mdemat:dae:InvalidProblem','Require an increasing residual interval.');end
name="be";if isfield(problem,'Method'),name=problem.Method;end
tableau=struct();if isfield(problem,'Tableau'),tableau=problem.Tableau;end
method=mdemat.common.dae.createIntegrator(name,tableau=tableau);
[candidate,work,info]=method.applySubflow(problem,accepted,interval(1),interval(2)-interval(1),work);
end
