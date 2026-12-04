function rootDomain(point,value,domain)
%ROOTDOMAIN A dtype is not a certificate of complex differentiability.
% Realification is performed explicitly by the caller, never by guessed AD.
if domain=="complexlinear",return;end
if ~isreal(point)||~isreal(value)
    error('mdemat:optimize:DerivativeDomain', ...
        'Complex Newton data requires an explicit complexLinear contract, or a realified residual.');
end
end
