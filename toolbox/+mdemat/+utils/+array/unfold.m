function matrix = unfold(tensor, shape, mode)
%UNFOLD Move one declared logical axis to rows; flatten others column-major.
%   The input must have the stated shape, modulo trailing singleton storage.
%   Declaring a different reshape is not an implicit part of this operation.
validateattributes(shape,{'numeric'},{'real','finite','vector','nonempty','integer','nonnegative'});
validateattributes(mode,{'numeric'},{'real','finite','scalar','integer','positive','<=',numel(shape)});
shape=double(shape(:).');
if isscalar(shape),shape=[shape,1];end
if any(shape>flintmax) || prod(shape)>flintmax,error('mdemat:linalg:TensorShape','The logical shape exceeds exact index capacity.');end
actual=size(tensor);n=max(numel(actual),numel(shape));
actual(end+1:n)=1;expected=shape;expected(end+1:n)=1;
if ~isequal(actual,expected),error('mdemat:linalg:TensorShape','Input storage does not match the declared logical shape.');end
order=[mode,setdiff(1:numel(shape),mode,'stable')];
if issparse(tensor)
    % A native sparse input has only two stored axes. Declared trailing
    % singleton modes can use two-dimensional views without dense expansion.
    if mode==1,matrix=tensor;
    elseif mode==2,matrix=tensor.';
    else,matrix=reshape(tensor,1,prod(shape));end
    return
end
matrix=reshape(permute(tensor,order),shape(mode),prod(shape(order(2:end))));
end
