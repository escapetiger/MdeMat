function A = derivativeMatrix(plan,options)
%DERIVATIVEMATRIX Sparse Kronecker representation of one derivative term.
arguments
    plan (1,1) struct
    options.term (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 1
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end
[~,shape,count]=fdmValidatePlan(plan);
if options.term>size(plan.Orders,1),error('mdemat:fdm:DerivativeOrder','Unknown derivative term.');end
axisFactors=cell(1,numel(shape));estimated=1;
for axis=1:numel(shape)
    m=plan.Orders(options.term,axis);
    if m==0
        fdmBudget(24*shape(axis)+8*(shape(axis)+1),options.maxBytes);factor=speye(shape(axis));
    else
        factor=mdemat.common.fdm.stencilMatrix(plan.AxisStencils{axis}{m},maxBytes=options.maxBytes);
        extension=plan.AxisExtensions{axis};
        if ~isempty(extension)
            fdmBudget(40*nnz(factor)*max(1,max(sum(spones(extension.Eext),2)))+8*(shape(axis)+1),options.maxBytes);
            factor=factor*extension.Eext;
        end
    end
    estimated=estimated*nnz(factor);fdmBudget(48*estimated+16*(count+1),options.maxBytes);
    axisFactors{axis}=factor;
end
A=axisFactors{end};for axis=numel(shape)-1:-1:1,A=kron(A,axisFactors{axis});end
end
