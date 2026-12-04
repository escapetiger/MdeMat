function buffer=cooAppend(buffer,rows,columns,local)
%COOAPPEND Append one local block, coalescing duplicates at bounded chunk size.
if ~isequal(size(local),[numel(rows),numel(columns)])
    error('mdemat:fem:LocalShape','Triplet block dimensions differ from row/column incidence.');
end
% A single local block is already bounded by its caller's local workspace.
[i,j,v]=find(local);i=rows(i);j=columns(j);first=1;
while first<=numel(v)
    if buffer.Used==buffer.Capacity
        buffer.Matrix=buffer.Matrix+sparse(buffer.Rows,buffer.Columns,buffer.Values,buffer.NRows,buffer.NColumns);
        buffer.Used=0;
    end
    count=min(numel(v)-first+1,buffer.Capacity-buffer.Used);target=buffer.Used+(1:count);source=first:first+count-1;
    buffer.Rows(target)=i(source);buffer.Columns(target)=j(source);buffer.Values(target)=v(source);
    buffer.Used=buffer.Used+count;first=first+count;
end
end
