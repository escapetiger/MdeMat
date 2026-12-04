function app=ExperimentWindow(options)
%EXPERIMENTWINDOW Open the native MATLAB numerical experiment GUI.
%   APP=ExperimentWindow() is mdemat.experiments(). Choose a mathematical
%   problem, spatial dimension and study type, then start explicitly.
%   Edit typed options directly; Reset restores source/file inheritance.
%   Enumerated options use selection controls. plotInterval selects a fixed
%   observation interval; plotTimes selects explicit nodes. The GUI shows
%   the effective [0,T]. Requested snapshots can be replayed.
%   APP.close() requests a safe stop and releases only GUI-owned resources.
%   The default GUI requires MATLAB R2025b, with no Python/PCT dependency.
arguments
    options.visible (1,1) string {mustBeMember(options.visible,["on","off"])} = "on"
end
app=mdemat.experiments(visible=options.visible);
end
