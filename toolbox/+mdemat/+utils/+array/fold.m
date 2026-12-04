function tensor = fold(matrix, shape, mode)
%FOLD Invert column-major mode unfolding with explicit logical axes.
%   size(matrix)=[shape(mode),prod(shape(otherAxes))]. Trailing singleton
%   dimensions follow MATLAB's storage convention; zero axes are preserved.
[shape,order]=axesOrder(shape,mode);
expected=[shape(mode),prod(shape(order(2:end)))];
if ~ismatrix(matrix) || ~isequal(size(matrix),expected)
    error('mdemat:linalg:TensorShape','The matrix does not match the declared unfolding axes.');
end
if issparse(matrix)
    if any(shape(3:end)~=1)
        error('mdemat:linalg:SparseTensorShape', ...
            'Native sparse storage supports two dimensions; explicitly convert to full for a true ND target.');
    end
    if mode==2,tensor=reshape(matrix,shape(2),shape(1)).';
    else,tensor=reshape(matrix,shape(1),shape(2));end
    return
end
tensor=ipermute(reshape(matrix,shape(order)),order);
end
function [shape,order]=axesOrder(shape,mode)
validateattributes(shape,{'numeric'},{'real','finite','vector','nonempty','integer','nonnegative'});
validateattributes(mode,{'numeric'},{'real','finite','scalar','integer','positive','<=',numel(shape)});
shape=double(shape(:).');
if isscalar(shape),shape=[shape,1];end
if any(shape>flintmax) || prod(shape)>flintmax,error('mdemat:linalg:TensorShape','The logical shape exceeds exact index capacity.');end
order=[mode,setdiff(1:numel(shape),mode,'stable')];
end
