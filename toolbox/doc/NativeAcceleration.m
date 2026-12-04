function result=NativeAcceleration()
%NATIVEACCELERATION Optional C stencil action with a portable MATLAB reference.
%   Run from an enabled toolbox after adding this doc directory. No compiler
%   is needed to use the portable path or an already built host kernel.
%
%   Checkout build, from a fresh MATLAB process with a selected C compiler:
%       buildtool nativeTest
%   The explicit job builds and validates the host kernel. Ordinary unit
%   tests and MATLAB operation require no compiler. Generated binaries are
%   ignored by Git; editable C source remains part of the toolbox payload.
%
%   applyStencil(...,backend="auto") selects supported native operations.
%   backend="matlab" explicitly uses the portable implementation.
%   backend="native" requires a compatible compiled kernel and supported
%   numeric storage/range. Automatic mode retains portable extreme-range and
%   complex-cancellation storage behavior instead of weakening the contract.
x=(0:16).'/16;
stencil=mdemat.common.fdm.axisStencil(x,1,width=5,uniform=true);
values=[sin(2*pi*x),cos(2*pi*x)];
matrix=mdemat.common.fdm.stencilMatrix(stencil);
reference=mdemat.common.fdm.applyStencil(stencil,values,backend="matlab");
automatic=mdemat.common.fdm.applyStencil(stencil,values);
assert(max(abs(reference-matrix*values),[],'all')<2e-13, ...
    'mdemat:guide:Stencil','The portable action differs from its explicit matrix.');
assert(max(abs(automatic-reference),[],'all')<2e-13, ...
    'mdemat:guide:Stencil','Automatic action differs from the portable reference.');
result=struct('Coordinates',x,'Samples',values,'Derivative',automatic, ...
    'PortableDerivative',reference,'ExactDerivative',[2*pi*cos(2*pi*x),-2*pi*sin(2*pi*x)], ...
    'Version','1.0.0');
end
