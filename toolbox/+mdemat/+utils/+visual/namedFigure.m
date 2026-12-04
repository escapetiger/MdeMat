function [figure, registry] = namedFigure(registry, key, options)
%NAMEDFIGURE Reuse only an explicitly owned figure within one research run.
%   The caller stores REGISTRY as an ordinary struct of owned figure handles.
%   Numeric MATLAB figure identifiers and unrelated current windows are never
%   searched. Reusing a live window retains user placement and resizing.
%   A new window tiles the still-automatic windows in this registry on the
%   primary display. Manually moved/resized and explicitly placed windows
%   retain their geometry. Excess automatic windows cascade within the screen.
arguments
    registry (1, 1) struct
    key {mustBeTextScalar}
    options.name (1, 1) string = string(key)
end
key = char(key);
if ~isvarname(key)
    error('mdemat:execution:StudyFigureKey', 'Figure keys must be valid identifiers.');
end
if isfield(registry, key) && isscalar(registry.(key)) && isgraphics(registry.(key), 'figure')
    figure = registry.(key);
    set(groot, 'CurrentFigure', figure);
else
    previous = get(groot, 'CurrentFigure');
    figure = mdemat.utils.visual.createFigure(name=options.name, makeCurrent=true);
    registry.(key) = figure;
    try
        arrangeAutomaticWindows(registry);
    catch exception
        if isgraphics(figure, 'figure'), delete(figure); end
        if isempty(previous) || isgraphics(previous, 'figure')
            set(groot, 'CurrentFigure', previous);
        end
        rethrow(exception);
    end
end
end

function arrangeAutomaticWindows(registry)
entries = struct2cell(registry);
live = cellfun(@(value) isscalar(value) && isgraphics(value, 'figure'), entries);
figures = entries(live);
units = get(groot, 'Units');
guard = onCleanup(@() set(groot, 'Units', units));
set(groot, 'Units', 'pixels');
positions = mdemat.utils.visual.figurePositions(numel(figures), ...
    get(groot, 'ScreenSize'), minimumSize=[360, 280]);
for k = 1:numel(figures)
    fig = figures{k};
    if ~isappdata(fig, 'MdeMatAutomaticOuterPosition'), continue; end
    previousUnits = fig.Units;
    figureGuard = onCleanup(@() restoreUnits(fig, previousUnits));
    fig.Units = 'pixels';
    last = getappdata(fig, 'MdeMatAutomaticOuterPosition');
    if all(abs(fig.OuterPosition-last) <= 1)
        fig.OuterPosition = positions(k, :);
        setappdata(fig, 'MdeMatAutomaticOuterPosition', fig.OuterPosition);
    end
    clear figureGuard
end
end

function restoreUnits(fig, units)
if isgraphics(fig, 'figure'), fig.Units = units; end
end
