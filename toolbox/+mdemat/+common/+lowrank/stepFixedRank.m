function field=stepFixedRank(field,rhs,interval)
%STEPFIXEDRANK One candidate from the actual K-S-L method, without committing a clock.
arguments
    field (1,1) mdemat.data.lowrank.MatrixFactors
    rhs (1,1) function_handle
    interval (1,2) double {mustBeReal,mustBeFinite}
end
if interval(2)<=interval(1)||field.Rank==0
    error('mdemat:lowrank:StepInterval','Require a positive step and positive representation rank.');
end
method=mdemat.common.lowrank.KslIntegrator();
field=method.applySubflow(field,rhs,interval(1),interval(2)-interval(1));
end
