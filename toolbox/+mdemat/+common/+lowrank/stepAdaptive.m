function [field,report] = stepAdaptive(field,rhs,interval,options)
%STEPADAPTIVE One factor-valued Euler retraction and moment correction.
%   Compression tolerance bounds the represented truncation, not time error.
%   INTERVAL contains the exact accepted/proposed endpoints. The candidate is
%   a value; no accepted clock or history is mutated by this numerical kernel.
arguments
    field mdemat.data.lowrank.MatrixFactors
    rhs function_handle
    interval (1,2) double {mustBeReal,mustBeFinite}
    options.RelativeTolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 1e-8
    options.AbsoluteTolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 0
    options.MaxRank (1,1) double {mustBeReal,mustBeFinite,mustBePositive,mustBeInteger} = min(field.Shape)
    options.leftMoment (:,1) double {mustBeFinite} = []
    options.rightMoment (:,1) double {mustBeFinite} = []
    options.preserveMoment (1,1) logical = false
end
if interval(2)<=interval(1)
    error('mdemat:lowrank:StepInterval','A numerical step needs a strictly positive representable interval.');
end
method=mdemat.common.lowrank.EulerRetractionIntegrator( ...
    relativeTolerance=options.RelativeTolerance,absoluteTolerance=options.AbsoluteTolerance, ...
    maxRank=options.MaxRank,leftMoment=options.leftMoment,rightMoment=options.rightMoment, ...
    preserveMoment=options.preserveMoment);
[field,report]=method.applySubflow(field,rhs,interval(1),interval(2)-interval(1));
end
