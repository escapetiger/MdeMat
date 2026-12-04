function [result, report] = applySeparated(left, right, field, options)
%APPLYSEPARATED Apply sum_j left{j}*F*right{j}' to a factorized field.
%   Contractions are formed from factors and a block core; the full field and
%   global Kronecker operator are not materialized. Compression error is explicit.
%   Each term may be a square matrix or a function acting on its factor
%   columns. RIGHT{j}(V) denotes R_j*V, hence the represented action F*R_j'.
arguments
    left cell
    right cell
    field mdemat.data.lowrank.MatrixFactors
    options.RelativeTolerance (1, 1) double {mustBeNonnegative,mustBeFinite} = 0
    options.MaxRank (1, 1) double {mustBeNonnegative} = Inf
    options.MaxIntermediateBytes (1,1) double {mustBePositive,mustBeFinite} = 2^30
end
if numel(left) ~= numel(right)
    error('mdemat:lowrank:Terms', 'Left/right operator term counts must agree.');
end
shape = field.Shape;
width=numel(left)*field.Rank;
bytes=16*(width*(shape(1)+shape(2))+width^2);
if ~isfinite(bytes) || bytes>options.MaxIntermediateBytes
    error('mdemat:lowrank:Capacity','Separated action exceeds its explicit intermediate-storage budget.');
end
U=zeros(shape(1),width,'like',field.U);V=zeros(shape(2),width,'like',field.V);
S=zeros(width,'like',field.S);
for term = 1:numel(left)
    columns=(term-1)*field.Rank+(1:field.Rank);
    U(:,columns)=applyTerm(left{term},field.U,shape(1));
    V(:,columns)=applyTerm(right{term},field.V,shape(2));
    S(columns,columns)=field.S;
end

[result, report] = mdemat.common.lowrank.compress(U, S, V, ...
    LeftMetric=field.LeftMetric, RightMetric=field.RightMetric, ...
    Axes=field.Axes, RelativeTolerance=options.RelativeTolerance, MaxRank=options.MaxRank);
end

function result=applyTerm(operator,factors,n)
if isa(operator,'function_handle')
    result=operator(factors);
    if ~isa(result,'double') || ~isequal(size(result),size(factors)) || any(~isfinite(result),'all')
        error('mdemat:lowrank:OperatorAction','An operator action must preserve finite factor-column axes.');
    end
else
    validateattributes(operator,{'double'},{'finite','size',[n,n]});
    result=operator*factors;
end
end
