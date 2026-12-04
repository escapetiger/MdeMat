function [G,x0,unpack,scale]=realifyResidual(F,z0,residualScale)
%REALIFYRESIDUAL Explicitly express C^n -> C^n equations on R^(2n).
%   x=[real(z);imag(z)], G(x)=[real(F(z));imag(F(z))]. This is a
%   variable transformation, not a claim that F has a complex derivative.
%   UNPACK maps one real working column back to one complex physical column;
%   SCALE duplicates the positive physical residual-row scales. Callback
%   evaluation count and exceptions remain those of F, without probing it.
arguments
    F (1,1) function_handle
    z0 {mustBeFloat,mustBeFinite,mustBeVector,mustBeNonempty}
    residualScale {mustBeNumeric,mustBeReal,mustBeFinite,mustBePositive}=1
end
n=numel(z0);prototype=z0(:);
if isscalar(residualScale),residualScale=repmat(double(residualScale),n,1);
elseif ~isvector(residualScale)||numel(residualScale)~=n
    error('mdemat:optimize:ScaleShape','Realification needs one scale per physical equation.');
else
    residualScale=double(residualScale(:));
end
x0=[real(prototype);imag(prototype)];scale=[residualScale;residualScale];
G=@evaluate;unpack=@restore;
    function z=restore(x)
        if ~isfloat(x)||~isreal(x)||~isequal(size(x),[2*n,1])|| ...
                ~strcmp(class(x),class(prototype))||~allfinite(x)
            error('mdemat:optimize:RealificationShape','Use a finite real working column with the original floating class.');
        end
        z=complex(x(1:n),x(n+1:end));
    end
    function value=evaluate(x)
        physical=F(restore(x));
        if ~isfloat(physical)||~isequal(size(physical),[n,1])||~strcmp(class(physical),class(prototype))
            error('mdemat:optimize:ResidualShape','The physical residual must preserve its floating column axes.');
        end
        value=[real(physical);imag(physical)];
    end
end
