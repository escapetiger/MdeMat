function ids=dofIndices(space,elements,localDofs)
%DOFINDICES Canonical-dual global IDs, local rows by selected-cell columns.
if nargin<2,ids=space.dofIndices();else,ids=space.dofIndices(elements);end
if nargin>=3
    assert(isnumeric(localDofs)&&isreal(localDofs)&&(isvector(localDofs)||isempty(localDofs))&& ...
        all(isfinite(localDofs))&&all(localDofs==fix(localDofs))&& ...
        all(localDofs>=1&localDofs<=space.NLocalDofs),'mdemat:fem:DofIds','Invalid local DoF IDs.');
    ids=ids(localDofs,:);
end
end
