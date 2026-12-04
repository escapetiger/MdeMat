function A=cooFinish(buffer)
%COOFINISH Coalesce the final occupied triplet chunk into native sparse storage.
k=1:buffer.Used;
A=buffer.Matrix+sparse(buffer.Rows(k),buffer.Columns(k),buffer.Values(k),buffer.NRows,buffer.NColumns);
end
