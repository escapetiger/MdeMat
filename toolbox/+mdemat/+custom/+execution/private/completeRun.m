function report = completeRun(scheme, tracker, timer, state, status, failure, settings)
%COMPLETERUN Publish a value report without masking the numerical failure.
if nargin < 6, failure = []; end
if nargin < 7, settings = scheme.Observation.Runtime; end
identifier = ''; message = '';
if ~isempty(failure), identifier = failure.identifier; message = failure.message; end
report = tracker.finish(status, identifier, message);
publication = tic;
report.KernelTimers = struct();
if ~isempty(timer)
    try
        report.KernelTimers = timer.snapshot();
    catch timerFailure
        report.ObservationErrors(end+1) = struct('Phase','KernelTimers', ...
            'Identifier',timerFailure.identifier,'Message',timerFailure.message);
    end
end
if ismethod(scheme, 'checkpointSummary'), report.CheckpointSchedule = scheme.checkpointSummary(); end
if isprop(scheme,'LastSolveReport'), report.LinearSolve = scheme.LastSolveReport; end
if isfield(scheme.Derived,'timeStepPolicy'), report.TimeStepPolicy = scheme.Derived.timeStepPolicy; end
try
    report.StateDescription = state.describe();
catch descriptionFailure
    report.StateDescription = struct('Type', class(state), 'DofNames', {{}});
    report.ObservationErrors(end+1) = struct('Phase', 'StateDescription', ...
        'Identifier', descriptionFailure.identifier, 'Message', descriptionFailure.message);
end
displayFailure = reportRun( ...
    report, settings, report.StateDescription);
if ~isempty(displayFailure), report.ObservationErrors(end+1) = displayFailure; end
% The displayed report is a pre-publication snapshot; the returned report
% also accounts for producing that final summary and its value metadata.
seconds = toc(publication);
report.ElapsedSeconds = report.ElapsedSeconds+seconds;
report.StageSeconds.Reporting = report.StageSeconds.Reporting+seconds;
if ~isempty(report.ObservationErrors), report.ObserverStatus = 'FAILED'; end
scheme.storeRunReport(report);
end
