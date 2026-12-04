function result = khatrirao(first,varargin)
%KHATRIRAO Column-wise Kronecker product, including explicit zero-column shape.
%   khatrirao(A,B,C) or khatrirao({A,B,C}) has columns kron(A(:,k),kron(B(:,k),C(:,k))).
if iscell(first)
    if ~isempty(varargin),error('mdemat:linalg:Factors','Use a cell list or separate matrices, not both.');end
    factors=first;
else
    factors=[{first},varargin];
end
if isempty(factors),error('mdemat:linalg:Factors','At least one factor is required.');end
columns=size(factors{1},2);
for index=1:numel(factors)
    if ~(isnumeric(factors{index})||islogical(factors{index})) || ...
            ~ismatrix(factors{index}) || size(factors{index},2)~=columns
        error('mdemat:linalg:Factors','Factors must be matrices with identical column counts.');
    end
end
result=factors{end};
for index=numel(factors)-1:-1:1
    factor=factors{index};rows=size(factor,1)*size(result,1);
    if isfloat(factor) && isfloat(result) && ~issparse(factor) && ~issparse(result)
        % Row order is kron(factor(:,k),result(:,k)): the right factor
        % varies fastest. Broadcasting creates only the final dense product,
        % avoiding one native KRON invocation and column copy per sample.
        result=reshape(reshape(factor,1,size(factor,1),columns).* ...
            reshape(result,size(result,1),1,columns),rows,columns);
        continue
    end
    prototype=kron(zeros(1,'like',factor),zeros(1,'like',result));
    next=zeros(rows,columns,'like',prototype);
    for column=1:columns,next(:,column)=kron(factor(:,column),result(:,column));end
    result=next;
end
end
