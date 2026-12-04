function [trial,trialF,accepted,reason,trials] = rootLineSearch(evaluate,x,F,step,options,logResidual,slopeRatio)
%ROOTLINESEARCH Bounded residual-norm/Armijo tests, retaining accepted state.
trial = x; trialF = F; accepted = false; trials = 0;
reason = "lineSearchFailure";
length = options.damping;
if isfield(options,'relaxationMode') && options.relaxationMode, length = options.relaxation; end
search = options.lineSearchOpts;
limit = search.maxSteps;
if options.lineSearch == "none", limit = 1; end
for attempt = 1:limit
    candidate = x+cast(length,'like',x)*step;
    if isequal(candidate,x), reason = "stagnation"; return; end
    if allfinite(candidate)
        candidateF = evaluate(candidate);
        trials = trials+1;
        if allfinite(candidateF)
            candidateLogNorm = rootLogNorm(candidateF,options.residualScale);
            permitted = true;
            if options.lineSearch == "backtracking"
                decrease = 1-search.sufficientDecrease*length;
                permitted = decrease >= 0 && candidateLogNorm <= logResidual+log(decrease);
            elseif options.lineSearch == "armijo"
                % slopeRatio=psi'(x;s)/norm(Df^-1 F)^2; divide the
                % Armijo inequality by norm(Df^-1 F)^2 before comparing.
                rhs = 1+2*search.sufficientDecrease*length*slopeRatio;
                permitted = rhs >= 0 && 2*(candidateLogNorm-logResidual) <= log(rhs);
            end
            if permitted
                trial = candidate; trialF = candidateF; accepted = true; reason = "accepted"; return;
            end
        elseif options.lineSearch == "none"
            reason = "nonfiniteTrial"; return;
        end
    elseif options.lineSearch == "none"
        reason = "nonfiniteTrial"; return;
    end
    length = length*search.contractionRate;
    if length < search.minStep, break; end
end
end
