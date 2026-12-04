function values=sampleField(space,coefficients,plan,options)
%SAMPLEFIELD Reconstruct intrinsic values separately from coefficient fields.
% Native default: nv-by-nPoints-by-nFields. Compiled default retains the old
% scalar nFields-by-nPoints layout. valueLayout="componentsFirst" requests
% the explicit three-axis contract for either concrete representation.
arguments
    space (1,1) mdemat.common.fem.Space
    coefficients {mustBeNumeric}
    plan (1,1) struct
    options.valueLayout (1,1) string {mustBeMember(options.valueLayout,["auto","componentsFirst","fieldsFirst"])} = "auto"
end
ids=mdemat.common.fem.internal.validateSamplingPlan(space,plan);
nq=size(plan.Nodes,2);nf=size(coefficients,2);nv=space.Element.ValueShape;
if isempty(space.Element.Recipe)
    z=space.eval(plan.Nodes,coefficients,EI=ids,coefficientLayout="global").';
    values=reshape(z.',1,nq*numel(ids),nf);
else
    values=mdemat.common.fem.evaluateField(space,coefficients,plan.Nodes,elements=ids);
    values=reshape(values,nv,nq*numel(ids),nf);
end
layout=options.valueLayout;
if layout=="auto"
    if isempty(space.Element.Recipe),layout="fieldsFirst";else,layout="componentsFirst";end
end
if layout=="fieldsFirst"
    if nv~=1,error('mdemat:analysis:ValueLayout','fieldsFirst is a scalar compatibility layout.');end
    values=reshape(values,nq*numel(ids),nf).';
end
end
