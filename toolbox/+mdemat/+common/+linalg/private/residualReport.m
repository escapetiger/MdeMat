function report = residualReport(residual, rhs, candidate, tolerance, absoluteTolerance, logNormA)
%RESIDUALREPORT True-equation acceptance without norm overflow/underflow.
relative = Inf; backward = Inf; converged = false;
if allfinite(residual) && allfinite(candidate)
    numerator = logNorm2(residual);
    denominator = logNorm2(rhs);
    if numerator == -Inf
        relative = 0;
    elseif denominator ~= -Inf
        % Use a common scale for finite relative-residual reporting;
        % logarithms remain authoritative for acceptance.
        pivot = full(max([abs(real(residual));abs(imag(residual));abs(real(rhs));abs(imag(rhs));0]));
        relative = norm(residual/pivot,2)/norm(rhs/pivot,2);
    end
    if tolerance == 0 && absoluteTolerance == 0
        converged = all(residual == 0);
    else
        threshold = max(log(absoluteTolerance),log(tolerance)+denominator);
        if isnan(threshold), threshold = log(absoluteTolerance); end
        converged = numerator <= threshold;
    end
    backward = NaN;
    if ~isnan(logNormA)
        terms = [logNormA+logNorm1(candidate),logNorm1(rhs)];
        terms(isnan(terms)) = -Inf; % 0*0 has norm zero.
        largest = max(terms);
        if largest == -Inf
            backward = Inf;
            if numerator == -Inf, backward = 0; end
        else
            backward = exp(logNorm1(residual)-largest-log(sum(exp(terms-largest))));
        end
    end
end
report = struct('converged',converged,'relativeResidual',relative, ...
    'trueResidualNorm',norm(residual,2),'backwardResidual',backward);
end

function value = logNorm2(v)
pivot = max([abs(real(v(:)));abs(imag(v(:)));0]);
value = -Inf;
if pivot ~= 0, value = log(double(pivot))+log(double(norm(v/pivot,2))); end
end
