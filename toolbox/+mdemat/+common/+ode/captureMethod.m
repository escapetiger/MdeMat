function saved=captureMethod(work)
%CAPTUREMETHOD Accepted ODE values without disposable numerical factors.
saved=work;
if isstruct(saved)&&isfield(saved,'Cache'),saved.Cache={};end
end
