function ids=selection(space,ids)
if ~isnumeric(ids)||~isreal(ids)||~isvector(ids)&&~isempty(ids)||any(~isfinite(ids))||any(ids~=fix(ids))||any(ids<1|ids>space.NMeshElements)
    error('mdemat:fem:Selection','Elements must be valid integer cell IDs.');
end
ids=double(ids(:).');
end
