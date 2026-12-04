function V=fdmAxisApply(U,shape,axis,stencil,extension,operation,maxBytes)
%FDMAXISAPPLY Axis-only tensor action. No global matrix or coordinate tensor.
d=numel(shape);q=size(U,2);order=[axis,1:axis-1,axis+1:d,d+1];
T=reshape(U,[shape,q,1]);T=permute(T,order);other=prod(shape)/shape(axis)*q;
T=reshape(T,shape(axis),other);
if operation=="normal"
    if ~isempty(extension),T=extension.Eext*T;end
    T=mdemat.common.fdm.applyStencil(stencil,T,operation=operation,maxBytes=maxBytes);
else
    T=mdemat.common.fdm.applyStencil(stencil,T,operation=operation,maxBytes=maxBytes);
    if ~isempty(extension)
        if operation=="adjoint",T=extension.Eext'*T;else,T=extension.Eext.'*T;end
    end
end
axisShape=[shape(axis),shape(1:axis-1),shape(axis+1:d),q];
T=reshape(T,[axisShape,1]);T=ipermute(T,order);V=reshape(T,prod(shape),q);
end
