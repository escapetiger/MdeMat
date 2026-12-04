function vector=scatterVector(test,block)
%SCATTERVECTOR Add physical-dual loads, retaining independent field axes.
arguments
    test
    block (1,1) struct
end
assert(all(isfield(block,{'Values','BasisConvention','TestSpaceId','TestElements'}))&& ...
    string(block.BasisConvention)=="physicalDual"&&isequal(block.TestSpaceId,test.Identity), ...
    'mdemat:fem:BlockBinding','Load block must bind to this physical-dual space.');
elements=block.TestElements(:);indices=(1:test.NLocalDofs).';nl=test.NLocalDofs;
if isfield(block,'TestDofs'),indices=block.TestDofs(:);end
assert(all(isfinite([elements;indices]))&&all([elements;indices]==fix([elements;indices]))&& ...
    all(elements>=0&elements<=test.NMeshElements)&&all(indices>=1&indices<=nl), ...
    'mdemat:common:fem:scatterVector:InvalidInput','Invalid cell/local DoF selection.');
values=block.Values;assert(isnumeric(values),'mdemat:fem:LoadShape','Load values must be numeric.');
if isempty(elements)
    shape=size(values);
    if size(values,1)==0,nf=prod(shape(2:end));else,nf=prod(shape(3:end));end
    vector=sparse(test.NGlobalDofs,nf);return
end
nf=numel(values)/(nl*numel(elements));
assert(nf==fix(nf),'mdemat:common:fem:scatterVector:InvalidInput','Local load axes must match selected cells.');
vector=sparse(test.NGlobalDofs,nf);
if isempty(indices)||nf==0,return;end
keep=elements>0;
% Packed 2-D views preserve legitimate sparse multi-field data.
values=reshape(values,nl,[]);values=values(indices,repmat(keep,nf,1));
ids=test.dofIndices(elements(keep));ids=ids(indices,:);
rows=repmat(ids(:),nf,1);columns=repelem((1:nf).',numel(ids));
vector=scatterSparse(rows,columns,values,test.NGlobalDofs,nf);
end
