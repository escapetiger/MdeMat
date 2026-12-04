function scope=observeProgress(callback)
%OBSERVEPROGRESS Observe live progress snapshots within an explicit scope.
%   S=observeProgress(@acceptSnapshot) returns an onCleanup resource. Keep S
%   alive during an operation; clearing S unsubscribes, including on failure.
%   When a nested callback captures S through its shared workspace, explicitly
%   clear S before returning to break that MATLAB closure reference cycle.
%   Listeners see value snapshots only. They cannot change runtime settings,
%   numerical acceptance or cancellation. Exceptions disable only that listener
%   and are recorded by the emitting monitor. Nested broadcasts are skipped.
if ~isa(callback,'function_handle') || ~isscalar(callback)
    error('mdemat:analyze:ProgressObserver','Supply one progress observation callback.');
end
id=progressObservation('add',callback);
scope=onCleanup(@()progressObservation('remove',id));
end
