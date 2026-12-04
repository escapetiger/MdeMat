function [T,condition]=solveDualTransform(D,C)
%SOLVEDUALTRANSFORM Equilibrated small physical-dual system; no shared state.
A=[D;C];nl=size(D,1);nc=size(A,2);
if size(A,1)~=nc,error('mdemat:fem:DualDimension','Candidate/dual dimensions are inconsistent.');end
rhs=[eye(nl);zeros(size(C,1),nl)];rows=sqrt(sum(abs(A).^2,2));
if any(rows==0)||any(~isfinite(rows)),error('mdemat:fem:Unisolvence','A physical dual row is zero.');end
scaled=A./rows;columns=sqrt(sum(abs(scaled).^2,1));
if any(columns==0),error('mdemat:fem:Unisolvence','A candidate is invisible to the duals.');end
scaled=scaled./columns;condition=rcond(scaled);
if ~isfinite(condition)||condition<10*eps*nc
    error('mdemat:fem:Unisolvence','The equilibrated physical-dual system is rank deficient.');
end
T=(scaled\(rhs./rows))./columns.';
end
