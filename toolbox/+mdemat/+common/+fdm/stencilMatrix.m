function A = stencilMatrix(stencil,options)
%STENCILMATRIX Explicit sparse local differentiation matrix.
arguments
    stencil (1,1) struct
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end
[r,c,v]=fdmStencilEntries(stencil,options.maxBytes);
fdmBudget(40*numel(v)+8*(stencil.SourceSize+1),options.maxBytes);
A=sparse(r,c,v,stencil.TargetSize,stencil.SourceSize);
end
