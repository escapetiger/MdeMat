function yes=isStopped(failure)
%ISSTOPPED Identify the dedicated safe-boundary control transfer.
yes=isa(failure,'MException')&&strcmp(failure.identifier,'mdemat:execution:Stopped');
end
