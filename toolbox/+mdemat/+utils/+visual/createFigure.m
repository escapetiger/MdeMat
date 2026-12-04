function fig = createFigure(options)
%CREATEFIGURE Create one owned, normally styled window within a monitor.
%   F=createFigure(name="profile",size=[800,600]) centers the complete window
%   on the primary monitor. monitor=0 selects the primary ScreenSize;
%   positive monitor selects a MonitorPositions row, which need not put the
%   primary display first on a multi-monitor desktop.
%   An explicit position=[left,bottom,width,height] takes precedence and is
%   retained exactly; size applies only to automatically positioned windows.
%   outerPosition instead specifies the complete window rectangle. It cannot
%   be combined with position. Automatic placement reserves a screen-edge
%   margin for taskbars/docks; no OS physical pixels are mixed with MATLAB
%   pixel coordinates. Small displays reduce automatic window dimensions.
%
%   The caller owns F. Root Units and CurrentFigure are restored, including
%   on failure. Explicit makeCurrent=true instead selects F for a following
%   axes/gca-based research demonstration. No global defaults are changed.
%   visible defaults to the caller's DefaultFigureVisible preference.
arguments
    options.name (1, 1) string = ""
    options.size (1, 2) double {mustBeReal, mustBeFinite, mustBePositive} = [560, 420]
    options.position (1, :) double {mustBeReal, mustBeFinite} = []
    options.outerPosition (1, :) double {mustBeReal, mustBeFinite} = []
    options.monitor (1, 1) double {mustBeReal, mustBeFinite, mustBeInteger, mustBeNonnegative} = 0
    options.visible (1, 1) string {mustBeMember(options.visible, ["on", "off"])} = ...
        string(get(groot, 'DefaultFigureVisible'))
    options.makeCurrent (1, 1) logical = false
end
if ~validRectangle(options.position) || ~validRectangle(options.outerPosition) || ...
        ~isempty(options.position) && ~isempty(options.outerPosition)
    error('mdemat:tools:visual:InvalidFigurePosition', ...
        'Supply either position or outerPosition as [left,bottom,positiveWidth,positiveHeight].');
end
oldUnits = get(groot, 'Units');
oldFigure = get(groot, 'CurrentFigure');
unitsGuard = onCleanup(@() set(groot, 'Units', oldUnits));
set(groot, 'Units', 'pixels');
monitors = get(groot, 'MonitorPositions');
position = options.position;
automatic = isempty(position) && isempty(options.outerPosition);
if automatic || ~isempty(options.outerPosition)
    if options.monitor == 0
        screen = get(groot, 'ScreenSize');
    elseif options.monitor <= size(monitors, 1)
        screen = monitors(options.monitor, :);
    else
        error('mdemat:tools:visual:InvalidMonitor', 'The requested monitor does not exist.');
    end
end
fig = [];
try
    if isempty(position)
        % Set the complete frame before showing it, avoiding an off-screen
        % default-window flash and accounting for native window decorations.
        fig = figure('Visible', 'off', 'WindowStyle', 'normal', ...
            'Units', 'pixels', 'Position', [1, 1, options.size], 'Name', options.name);
        outer = options.outerPosition;
        if automatic
            outer = mdemat.utils.visual.figurePositions(1, screen, size=fig.OuterPosition(3:4));
        end
        fig.OuterPosition = outer;
        if automatic
            setappdata(fig, 'MdeMatAutomaticOuterPosition', fig.OuterPosition);
        end
        fig.Visible = options.visible;
    else
        fig = figure('Visible', options.visible, 'WindowStyle', 'normal', ...
            'Units', 'pixels', 'Position', position, 'Name', options.name);
    end
    if options.makeCurrent
        set(groot, 'CurrentFigure', fig);
    else
        restoreCurrentFigure(oldFigure);
    end
catch exception
    if isgraphics(fig, 'figure'), delete(fig); end
    restoreCurrentFigure(oldFigure);
    rethrow(exception);
end
end

function tf = validRectangle(value)
tf = isempty(value) || numel(value) == 4 && all(value(3:4) > 0);
end

function restoreCurrentFigure(previous)
if isempty(previous) || isgraphics(previous, 'figure')
    set(groot, 'CurrentFigure', previous);
end
end
