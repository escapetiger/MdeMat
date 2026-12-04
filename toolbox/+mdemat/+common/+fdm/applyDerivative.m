function V = applyDerivative(plan,U,options)
%APPLYDERIVATIVE Tensor action of one linear derivative; no affine BC lift.
arguments
    plan (1,1) struct
    U (:,:) double {mustBeFinite}
    options.term (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 1
    options.operation (1,1) string {mustBeMember(options.operation,["normal","transpose","adjoint"])} = "normal"
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end
[~,shape,count]=fdmValidatePlan(plan);
if size(U,1)~=count||options.term>size(plan.Orders,1)
    error('mdemat:fdm:Shape','Input row count or term is outside the derivative plan.');
end
fdmBudget(48*numel(U),options.maxBytes);V=U;
axes=1:numel(shape);if options.operation~="normal",axes=fliplr(axes);end
for axis=axes
    m=plan.Orders(options.term,axis);if m==0,continue;end
    V=fdmAxisApply(V,shape,axis,plan.AxisStencils{axis}{m}, ...
        plan.AxisExtensions{axis},options.operation,options.maxBytes);
end
end
