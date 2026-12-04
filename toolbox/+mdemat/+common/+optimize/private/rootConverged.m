function value = rootConverged(residual,logNorm,initialLogNorm,options)
if options.fTol == 0 && options.relativeTolerance == 0
    value = all(residual == 0);
else
    relative = log(options.relativeTolerance)+initialLogNorm;
    if isnan(relative), relative = -Inf; end
    value = logNorm <= max(log(options.fTol),relative);
end
end
