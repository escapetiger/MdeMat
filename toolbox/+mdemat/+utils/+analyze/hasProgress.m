function enabled = hasProgress(value)
%HASPROGRESS An actual monitor is explicit; an empty policy creates nothing.
mdemat.utils.analyze.mustBeProgressSource(value);
enabled=mdemat.utils.analyze.isProgressMonitor(value) || ~isempty(fieldnames(value));
end
