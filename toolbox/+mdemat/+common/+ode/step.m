function [candidate,work,info]=step(problem,accepted,interval,work)
%STEP One ordinary step through its actual concrete method.
% A reusable caller should retain that method and call applySubflow directly.
if nargin<4,work=[];end
if numel(interval)~=2||interval(2)<=interval(1),error('mdemat:ode:InvalidStepSize','Require an increasing interval.');end
name="exrk4";if isfield(problem,'Method'),name=problem.Method;end
tableau=struct();if isfield(problem,'Tableau'),tableau=problem.Tableau;end
method=mdemat.common.ode.createIntegrator(name,tableau=tableau);
[candidate,work,info]=method.applySubflow(problem,accepted,interval(1),interval(2)-interval(1),work);
end
