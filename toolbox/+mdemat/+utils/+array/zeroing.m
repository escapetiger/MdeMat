function values = zeroing(values,tolerance)
%ZEROING Explicit absolute-value pruning; sparse work scales with stored nnz.
%   The default eps*1e3 is shape/type independent. Structural
%   matrices must not call this implicitly; scientific scales belong to caller.
arguments
    values {mustBeNumeric}
    tolerance double {mustBeScalarOrEmpty,mustBeReal,mustBeFinite,mustBeNonnegative} = eps*1e3
end
if isempty(tolerance),tolerance=eps*1e3;end
if issparse(values)
    [rows,columns,payload]=find(values);
    keep=~(abs(payload)<tolerance); % Preserve nonfinite diagnostics too.
    values=sparse(rows(keep),columns(keep),payload(keep),size(values,1),size(values,2));
else
    values(abs(values)<tolerance)=0;
end
end
