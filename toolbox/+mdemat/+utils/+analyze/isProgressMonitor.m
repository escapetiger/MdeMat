function valid = isProgressMonitor(value)
%ISPROGRESSMONITOR True for one live explicit observation owner.
valid=isa(value,'mdemat.utils.analyze.ProgressMonitor') && isscalar(value) && isvalid(value);
end
