function K = kronecker(varargin)
% KRONECKER Kronecker product of multiple matrices.
%
%   K = kronecker(A1, A2, ...) computes Kronecker product of all input
%   matrices, with operation carried out from right to left. Extends
%   MATLAB's built-in kron to handle multiple matrices.
%
%   K = kronecker(As) computes Kronecker product when input is a cell
%   array @a As of matrices.
%
%   This function extends MATLAB's built-in kron function to handle
%   multiple matrices efficiently. The operation is computed from right
%   to left, so kronecker(A, B, C) equals kron(A, kron(B, C)).
%   One factor is returned unchanged. With multiple factors the numeric
%   class and sparsity follow MATLAB kron, including logical promotion.
%
% See also:
%   mdemat.utils.array.khatrirao

if isempty(varargin), error('mdemat:linalg:Factors','At least one factor is required.'); end
if iscell(varargin{1})
    if numel(varargin) ~= 1
        error('mdemat:linalg:Factors','Use a cell list or separate matrices, not both.');
    end
    As = varargin{1};
else
    As = varargin;
end
if isempty(As) || ~isvector(As) || ...
        ~all(cellfun(@(value) (isnumeric(value)||islogical(value))&&ismatrix(value),As))
    error('mdemat:linalg:Factors','Supply a nonempty list of numeric/logical matrices.');
end
K = As{end};
for i = length(As) - 1:-1:1
    K = kron(As{i}, K);
end
end
