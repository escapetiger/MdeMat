function stats = rootSample(stats,F,step,options)
if options.storeHistory, index = numel(stats.fNorm)+1; else, index = 1; end
stats.fNorm(index) = exp(rootLogNorm(F,ones(numel(F),1)));
stats.scaledFNorm(index) = exp(rootLogNorm(F,options.residualScale));
stats.xNorm(index) = exp(rootLogNorm(step,ones(numel(step),1)));
stats.scaledStepNorm(index) = exp(rootLogNorm(step,options.variableScale));
stats.nlIter = stats.nlIter+1;
stats.outerIterations = stats.nlIter;
end
