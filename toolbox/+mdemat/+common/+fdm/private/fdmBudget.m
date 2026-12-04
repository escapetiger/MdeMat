function fdmBudget(bytes,maxBytes)
%FDMBUDGET Refuse unrepresentable/oversized allocations before constructing them.
if ~isscalar(maxBytes) || ~isreal(maxBytes) || isnan(maxBytes) || maxBytes <= 0 || ...
        ~isfinite(bytes) || bytes < 0 || bytes > maxBytes || bytes > flintmax
    error('mdemat:fdm:Capacity','Requested FDM allocation exceeds maxBytes or exact indexing capacity.');
end
end
