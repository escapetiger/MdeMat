function V = boundaryLift(plan,g,options)
%BOUNDARYLIFT Affine ghost load for one unmixed term.
%   G is boundary-line-by-face-by-field: tangential axes retain ndgrid order,
%   faces follow AxisExtensions{axis}.BoundaryOrdering. In 1-D use 1-by-face.
arguments
    plan (1,1) struct
    g double {mustBeFinite}
    options.term (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 1
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end
[~,shape,count]=fdmValidatePlan(plan);
if options.term>size(plan.Orders,1),error('mdemat:fdm:DerivativeOrder','Unknown derivative term.');end
active=find(plan.Orders(options.term,:)>0);
if numel(active)~=1||isempty(plan.AxisExtensions{active})
    if isempty(g),V=zeros(count,1);return;end
    error('mdemat:fdm:BoundaryLift','A nonempty load requires exactly one ghost-closed derivative axis.');
end
axis=active;extension=plan.AxisExtensions{axis};lines=count/shape(axis);faces=size(extension.Bext,2);
if size(g,1)~=lines||size(g,2)~=faces
    error('mdemat:fdm:Shape','Boundary data must be tangential-line-by-face-by-field.');
end
q=size(g,3);fdmBudget(48*count*q,options.maxBytes);
data=reshape(permute(reshape(g,[lines,faces,q]),[2,1,3]),faces,[]);
T=extension.Bext*data;stencil=plan.AxisStencils{axis}{plan.Orders(options.term,axis)};
T=mdemat.common.fdm.applyStencil(stencil,T,maxBytes=options.maxBytes);
d=numel(shape);order=[axis,1:axis-1,axis+1:d,d+1];
T=reshape(T,[shape(axis),shape(1:axis-1),shape(axis+1:d),q,1]);
T=ipermute(T,order);V=reshape(T,count,q);
end
