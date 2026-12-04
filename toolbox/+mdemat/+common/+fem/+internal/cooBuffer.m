function buffer=cooBuffer(nrows,ncols,maxBytes,expectedEntries)
%COOBUFFER Bounded numeric triplet workspace; output sparse storage is separate.
capacity=min(expectedEntries,max(1,floor(maxBytes/64)));
if maxBytes<64,error('mdemat:fem:MemoryBudget','The triplet workspace requires at least 64 bytes.');end
buffer=struct('Rows',zeros(capacity,1),'Columns',zeros(capacity,1), ...
    'Values',zeros(capacity,1),'Used',0,'Capacity',capacity, ...
    'Matrix',sparse(nrows,ncols),'NRows',nrows,'NColumns',ncols);
end
