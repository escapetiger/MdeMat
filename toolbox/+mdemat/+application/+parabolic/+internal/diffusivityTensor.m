function tensor = diffusivityTensor(value, dimensions)
%DIFFUSIVITYTENSOR Normalize one constant coercive diffusion tensor.
if ~isnumeric(value) || ~isreal(value) || ~ismatrix(value) || isempty(value) || any(~isfinite(value),'all')
    error('mdemat:parabolic:InvalidDiffusivity','D must be a finite real constant scalar or matrix.');
end
if ~isfloat(value), value = double(value); end
if isscalar(value), tensor = value*eye(dimensions);
elseif isequal(size(value),[dimensions,dimensions]), tensor = value;
else, error('mdemat:parabolic:DiffusivityShape','D must be scalar or d-by-d for this space.');
end
[~,failure] = chol(tensor/2+tensor.'/2);
if failure ~= 0
    error('mdemat:parabolic:InvalidDiffusivity','The symmetric part of D must be positive definite.');
end
end
