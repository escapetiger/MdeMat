function [lease,guard] = resourceCleanup(operation,work)
%RESOURCECLEANUP Capture an independent lease before the factory frame ends.
lease=mdemat.common.execution.internal.CleanupLease(operation,work);
guard=onCleanup(@()lease.close());
end
