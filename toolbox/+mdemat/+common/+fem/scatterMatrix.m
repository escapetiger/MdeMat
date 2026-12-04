function matrix=scatterMatrix(test,trial,block)
%SCATTERMATRIX Add physical-dual local blocks into a native rectangular sparse.
% Blocks bind both spaces and paired cells. CellTabulation already applies
% geometry/orientation. Duplicate entries add; zero neighbor IDs are omitted.
arguments
    test
    trial
    block (1,1) struct
end
required={'Values','BasisConvention','TestSpaceId','TrialSpaceId','TestElements','TrialElements'};
assert(all(isfield(block,required))&&string(block.BasisConvention)=="physicalDual"&& ...
    isequal(block.TestSpaceId,test.Identity)&&isequal(block.TrialSpaceId,trial.Identity), ...
    'mdemat:fem:BlockBinding','Local blocks must bind to these physical-dual spaces.');
left=block.TestElements(:);right=block.TrialElements(:);nt=test.NLocalDofs;nu=trial.NLocalDofs;
assert(numel(left)==numel(right)&&all(isfinite([left;right]))&& ...
    all([left;right]==fix([left;right]))&&all(left>=0&left<=test.NMeshElements)&& ...
    all(right>=0&right<=trial.NMeshElements), ...
    'mdemat:common:fem:scatterMatrix:InvalidInput','Invalid paired cell selection.');
it=(1:nt).';iu=(1:nu).';
if isfield(block,'TestDofs'),it=block.TestDofs(:);end
if isfield(block,'TrialDofs'),iu=block.TrialDofs(:);end
assert(all(isfinite([it;iu]))&&all([it;iu]==fix([it;iu]))&& ...
    all(it>=1&it<=nt)&&all(iu>=1&iu<=nu), ...
    'mdemat:common:fem:scatterMatrix:InvalidInput','Invalid local DoF selection.');
matrix=sparse(test.NGlobalDofs,trial.NGlobalDofs);keep=left>0&right>0;
if ~any(keep)||isempty(it)||isempty(iu),return;end
values=block.Values;
assert(isnumeric(values)&&size(values,1)==nt&&size(values,2)==nu, ...
    'mdemat:common:fem:scatterMatrix:InvalidInput','Local axes must match both local spaces.');
if ismatrix(values)
    [a,b,v]=find(values(it,iu));a=it(a);b=iu(b);
    l=test.dofIndices(left(keep));r=trial.dofIndices(right(keep));
    rows=l(a,:);columns=r(b,:);v=repmat(v(:),sum(keep),1);
else
    assert(size(values,3)==numel(left)&&ndims(values)<=3, ...
        'mdemat:common:fem:scatterMatrix:InvalidInput','Local page count must match cell pairs.');
    [a,b]=ndgrid(it,iu);l=test.dofIndices(left(keep));r=trial.dofIndices(right(keep));
    rows=l(a(:),:);columns=r(b(:),:);
    values=reshape(values,nt*nu,[]);v=values(a(:)+(b(:)-1)*nt,keep);v=v(:);
end
matrix=scatterSparse(rows,columns,v,test.NGlobalDofs,trial.NGlobalDofs);
end
