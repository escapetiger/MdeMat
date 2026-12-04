function time=retainedTime(result,source,includeDiagnosticTime)
%RETAINEDTIME Read declared accepted time without creating another clock.
if nargin<2,source=struct();end
if nargin<3,includeDiagnosticTime=true;end
time=[];
if isstruct(source)&&isscalar(source)&&isfield(source,'Time')
    time=valid(source.Time);if ~isempty(time),return;end
end
if isfield(result.Report,'ObservationReport')&&isstruct(result.Report.ObservationReport)&&isscalar(result.Report.ObservationReport)&& ...
        isfield(result.Report.ObservationReport,'Time')
    time=valid(result.Report.ObservationReport.Time);if ~isempty(time),return;end
end
if isfield(result,'Details')&&isfield(result.Details,'AcceptedBoundary')&& ...
        isstruct(result.Details.AcceptedBoundary)&&isscalar(result.Details.AcceptedBoundary)&& ...
        isfield(result.Details.AcceptedBoundary,'Time')
    time=valid(result.Details.AcceptedBoundary.Time);if ~isempty(time),return;end
end
if isstruct(result.Solution)&&isscalar(result.Solution)&&isfield(result.Solution,'Time')
    time=valid(result.Solution.Time);if ~isempty(time),return;end
end
if isfield(result.Report,'Time')
    value=result.Report.Time;
    if isstruct(value)&&isscalar(value)&&isfield(value,'FinalTime'),value=value.FinalTime;end
    time=valid(value);if ~isempty(time),return;end
end
hasState=isfield(result,'State')&&ismember(string(class(result.State)), ...
    ["mdemat.custom.execution.State","mdemat.custom.execution.SpatialState","mdemat.custom.execution.KineticState", ...
    "mdemat.application.plasma.HermiteState","mdemat.application.plasma.ApHermiteState", ...
    "mdemat.application.radiation.MacroMicroState"])&&isscalar(result.State)&&isvalid(result.State);
if hasState
    time=valid(result.State.AcceptedTime);if ~isempty(time),return;end
end
% A producer may retain its accepted observation label before losing its
% runtime clock. It is plain result metadata, never an integration clock or
% an inferred reference time. Prefer it to sparsely sampled diagnostics.
if isfield(result,'Details')&&isfield(result.Details,'AcceptedTime')
    time=valid(result.Details.AcceptedTime);if ~isempty(time),return;end
end
if hasState&&includeDiagnosticTime
    history=result.State.History;
    if isfield(history,'time')&&isnumeric(history.time)&&~isempty(history.time)
        time=valid(history.time(end));if ~isempty(time),return;end
    end
end
if isfield(result,'Details')&&isfield(result.Details,'finalTime'),time=valid(result.Details.finalTime);end
end
function time=valid(time)
if ~isnumeric(time)||~isreal(time)||~isscalar(time)||~isfinite(time),time=[];end
end
