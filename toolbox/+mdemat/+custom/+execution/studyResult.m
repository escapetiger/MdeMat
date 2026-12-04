function report = studyResult(scheme, state)
%STUDYRESULT Return the accepted output of a retained research run.
report = struct('schemaVersion', 1, 'scheme', class(scheme), ...
    'completed', true, 'diagnostics', state.History, ...
    'DisplayResolution',scheme.Observation.Plot.PointsPerDimension);
if isprop(scheme, 'TDisc')
    report.finalTime = scheme.TDisc.Time.Now;
    report.completed = scheme.TDisc.IsFinished;
end
end
