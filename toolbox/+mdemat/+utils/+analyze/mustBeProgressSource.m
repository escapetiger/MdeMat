function mustBeProgressSource(value)
%MUSTBEPROGRESSSOURCE Accept a scalar policy record or an actual monitor.
if ~(isstruct(value) && isscalar(value) || mdemat.utils.analyze.isProgressMonitor(value))
    error('mdemat:execution:InvalidProgress', ...
        'Runtime observations require a scalar settings struct or a live ProgressMonitor.');
end
end
