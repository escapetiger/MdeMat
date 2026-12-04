classdef TestWindowPlacement < matlab.unittest.TestCase
    % Automatic placement bounds complete windows while preserving ownership.
    methods (Test)
        function oneWindowUsesTheCenterOfAnyMonitor(test)
            screen = [-1920, -80, 1920, 1080];
            position = mdemat.utils.visual.figurePositions(1, screen);
            test.verifyEqual(position(1:2)+position(3:4)/2, ...
                screen(1:2)+screen(3:4)/2, AbsTol=1e-12);
            test.verifyEqual(position(3:4), [560, 420]);
        end

        function incompleteRowsAndTheCompleteGroupAreCentered(test)
            screen = [-1280, 1, 1920, 1080];
            positions = mdemat.utils.visual.figurePositions(5, screen);
            for indices = {1:3, 4:5}
                row = positions(indices{1}, :);
                midpoint = (row(1, 1)+row(end, 1)+row(end, 3))/2;
                test.verifyEqual(midpoint, screen(1)+screen(3)/2, AbsTol=1e-12);
            end
            low = min(positions(:, 2));
            high = max(positions(:, 2)+positions(:, 4));
            test.verifyEqual((low+high)/2, screen(2)+screen(4)/2, AbsTol=1e-12);
            test.verifyGreaterThanOrEqual(positions(:, 1:2), repmat(screen(1:2), 5, 1));
            test.verifyLessThanOrEqual(positions(:, 1:2)+positions(:, 3:4), ...
                repmat(screen(1:2)+screen(3:4), 5, 1));
        end

        function tinyScreensShrinkMarginsBeforeWindowDimensions(test)
            positions = mdemat.utils.visual.figurePositions(6, [0, 0, 3, 2]);
            test.verifyEqual(positions(:, 3:4), ones(6, 2));
            test.verifyGreaterThanOrEqual(positions(:, 1:2), zeros(6, 2));
            test.verifyLessThanOrEqual(positions(:, 1:2)+positions(:, 3:4), ...
                repmat([3, 2], 6, 1));
            test.verifyError(@() mdemat.utils.visual.figurePositions(5, [0, 0, 1, 1]), ...
                'mdemat:tools:visual:FigureBudgetExceeded');
            test.verifyError(@() mdemat.utils.visual.figurePositions(1, [0, 0, 0, 1]), ...
                'mdemat:tools:visual:InvalidScreen');
        end

        function readableWindowsCascadeWithinANegativeOriginScreen(test)
            screen = [-1920, -80, 1920, 1080];
            for count = [9, 16, 64]
                positions = mdemat.utils.visual.figurePositions(count, screen, ...
                    minimumSize=[360, 280]);
                verifyBounds(test, positions, screen);
                test.verifyGreaterThanOrEqual(positions(:, 3:4), ...
                    repmat([360, 280], count, 1));
                test.verifyGreaterThan(size(unique(positions, 'rows'), 1), 1);
            end
        end

        function narrowAndPortraitScreensKeepEveryWindowInside(test)
            for screen = {[-280, 50, 280, 520], [20, -1200, 900, 1200]}
                for count = [1, 9, 16, 64]
                    positions = mdemat.utils.visual.figurePositions(count, screen{1}, ...
                        minimumSize=[360, 280]);
                    verifyBounds(test, positions, screen{1});
                    test.verifyGreaterThan(positions(:, 3:4), zeros(count, 2));
                end
            end
        end

        function constructorPreservesRootAndHonorsAnExplicitPosition(test)
            units = get(groot, 'Units');
            previous = get(groot, 'CurrentFigure');
            guard = onCleanup(@() restoreRoot(units, previous));
            unrelated = figure('Visible', 'off');
            test.addTeardown(@() deleteOwned(unrelated));
            set(groot, 'Units', 'inches');
            set(groot, 'CurrentFigure', unrelated);
            requested = [75, 95, 320, 240];
            fig = mdemat.utils.visual.createFigure(position=requested, visible="off");
            test.addTeardown(@() deleteOwned(fig));
            test.verifyEqual(fig.Position, requested, AbsTol=1);
            test.verifyEqual(fig.WindowStyle, 'normal');
            test.verifyEqual(get(groot, 'Units'), 'inches');
            test.verifyEqual(get(groot, 'CurrentFigure'), unrelated);
            selected = mdemat.utils.visual.createFigure(visible="off", makeCurrent=true);
            test.addTeardown(@() deleteOwned(selected));
            test.verifyEqual(get(groot, 'CurrentFigure'), selected);
            figures = findall(groot, 'Type', 'figure');
            test.verifyError(@() mdemat.utils.visual.createFigure(monitor=realmax), ...
                'mdemat:tools:visual:InvalidMonitor');
            test.verifyEqual(findall(groot, 'Type', 'figure'), figures);
            test.verifyEqual(get(groot, 'Units'), 'inches');
            test.verifyError(@() mdemat.utils.visual.createFigure(position=[0, 0, 0, 1]), ...
                'mdemat:tools:visual:InvalidFigurePosition');
        end

        function explicitOuterPositionIncludesWindowDecorations(test)
            units = get(groot, 'Units');
            previous = get(groot, 'CurrentFigure');
            guard = onCleanup(@() restoreRoot(units, previous));
            set(groot, 'Units', 'inches');
            requested = [80, 100, 420, 330];
            fig = mdemat.utils.visual.createFigure(outerPosition=requested, visible="off");
            test.addTeardown(@() deleteOwned(fig));
            test.verifyEqual(fig.OuterPosition, requested, AbsTol=1);
            test.verifyEqual(get(groot, 'Units'), 'inches');
            test.verifyEqual(get(groot, 'CurrentFigure'), previous);
            test.verifyError(@() mdemat.utils.visual.createFigure( ...
                position=requested, outerPosition=requested, visible="off"), ...
                'mdemat:tools:visual:InvalidFigurePosition');
            test.verifyError(@() mdemat.utils.visual.createFigure( ...
                outerPosition=[0, 0, 1, 0], visible="off"), ...
                'mdemat:tools:visual:InvalidFigurePosition');
        end

        function defaultMonitorMeansThePrimaryScreen(test)
            units = get(groot, 'Units');
            previous = get(groot, 'CurrentFigure');
            guard = onCleanup(@() restoreRoot(units, previous));
            set(groot, 'Units', 'pixels');
            primary = get(groot, 'ScreenSize');
            screens = get(groot, 'MonitorPositions');
            set(groot, 'Units', 'inches');
            automatic = mdemat.utils.visual.createFigure(visible="off");
            test.addTeardown(@() deleteOwned(automatic));
            explicitPrimary = mdemat.utils.visual.createFigure(monitor=0, visible="off");
            test.addTeardown(@() deleteOwned(explicitPrimary));
            indexed = mdemat.utils.visual.createFigure(monitor=1, visible="off");
            test.addTeardown(@() deleteOwned(indexed));
            verifyBounds(test, automatic.OuterPosition, primary, 1);
            verifyBounds(test, explicitPrimary.OuterPosition, primary, 1);
            verifyBounds(test, indexed.OuterPosition, screens(1, :), 1);
            test.verifyEqual(get(groot, 'Units'), 'inches');
            test.verifyEqual(get(groot, 'CurrentFigure'), previous);
        end

        function ownedOuterRectanglesRemainOnScreenForManyFigures(test)
            units = get(groot, 'Units');
            previous = get(groot, 'CurrentFigure');
            guard = onCleanup(@() restoreRoot(units, previous));
            set(groot, 'Units', 'pixels');
            screen = get(groot, 'ScreenSize');
            panel = struct('Mode', 'custom', 'RenderFn', @drawSamples);
            for count = [9, 16]
                layouts = repmat(struct('Name', '', 'Size', [1, 1], 'Panels', panel), 1, count);
                for k = 1:count, layouts(k).Name = sprintf('window%d', k); end
                session = mdemat.utils.visual.Visualizer(layouts, visible="off");
                cleanup = onCleanup(@() session.finalize(force=true));
                session.initialize();
                positions = zeros(count, 4);
                for k = 1:count
                    fig = session.getFigure(layouts(k).Name);
                    positions(k, :) = fig.OuterPosition;
                end
                expected = mdemat.utils.visual.figurePositions(count, screen, ...
                    size=[560, 420], minimumSize=[360, 280]);
                test.verifyEqual(positions, expected, AbsTol=1);
                verifyBounds(test, positions, screen, 1);
                test.verifyGreaterThan(size(unique(positions, 'rows'), 1), 1);
                session.finalize(force=true);
                clear cleanup
            end
            test.verifyEqual(get(groot, 'CurrentFigure'), previous);
        end

        function borrowedWindowsUseNoOwnedSlotsAndUserMovesRemain(test)
            units = get(groot, 'Units');
            previous = get(groot, 'CurrentFigure');
            guard = onCleanup(@() restoreRoot(units, previous));
            set(groot, 'Units', 'pixels');
            screen = get(groot, 'ScreenSize');
            borrowed = figure('Visible', 'off', 'WindowStyle', 'normal', ...
                'Position', [45, 65, 280, 220]);
            test.addTeardown(@() deleteOwned(borrowed));
            originalPosition = borrowed.Position;
            originalStyle = borrowed.WindowStyle;
            originalVisibility = borrowed.Visible;
            panel = struct('Mode', 'custom', 'RenderFn', @drawSamples);
            layouts = struct('Name', 'borrowed', 'Size', [1, 1], ...
                'Panels', panel, 'Figure', borrowed);
            layouts(2) = layouts;
            layouts(2).Name = 'owned'; layouts(2).Figure = [];
            session = mdemat.utils.visual.Visualizer(layouts, visible="off");
            test.addTeardown(@() session.finalize(force=true));
            session.initialize();
            owned = session.getFigure('owned');
            test.verifyEqual(owned.OuterPosition, ...
                mdemat.utils.visual.figurePositions(1, screen, ...
                minimumSize=[360, 280]), AbsTol=1);
            dragged = [90, 110, 300, 230];
            owned.Position = dragged;
            session.render(struct());
            test.verifyEqual(owned.Position, dragged, AbsTol=1);
            test.verifyEqual(borrowed.Position, originalPosition, AbsTol=1);
            test.verifyEqual(borrowed.WindowStyle, originalStyle);
            test.verifyEqual(borrowed.Visible, originalVisibility);
            delete(owned);
            session.initialize();
            recreated = session.getFigure('owned');
            test.verifyTrue(isgraphics(recreated, 'figure'));
            test.verifyEqual(recreated.OuterPosition, ...
                mdemat.utils.visual.figurePositions(1, screen, ...
                minimumSize=[360, 280]), AbsTol=1);
            session.finalize(force=true);
            test.verifyTrue(isgraphics(borrowed, 'figure'));
        end

        function graphCreatesAScreenBoundedWindowOnlyWhenNeeded(test)
            units = get(groot, 'Units');
            previous = get(groot, 'CurrentFigure');
            guard = onCleanup(@() restoreRoot(units, previous));
            visible = get(groot, 'DefaultFigureVisible');
            visibilityGuard = onCleanup(@() set(groot, 'DefaultFigureVisible', visible));
            set(groot, 'DefaultFigureVisible', 'off');
            set(groot, 'Units', 'pixels');
            screen = get(groot, 'ScreenSize');
            set(groot, 'CurrentFigure', []);
            graph = mdemat.data.mesh.Graph([0, 0; 1, 1], [1, 2]);
            artists = plot(graph);
            fig = ancestor(artists.Vertices, 'figure');
            test.addTeardown(@() deleteOwned(fig));
            verifyBounds(test, fig.OuterPosition, screen, 1);
            manual = [65, 85, 280, 210];
            fig.Position = manual;
            plot(graph);
            test.verifyEqual(fig.Position, manual, AbsTol=1);
        end

        function namedWindowsReflowOnlyTheirAutomaticRegistryMembers(test)
            units = get(groot, 'Units');
            previous = get(groot, 'CurrentFigure');
            visible = get(groot, 'DefaultFigureVisible');
            rootGuard = onCleanup(@() restoreRoot(units, previous));
            visibleGuard = onCleanup(@() set(groot, 'DefaultFigureVisible', visible));
            set(groot, 'DefaultFigureVisible', 'off');
            set(groot, 'Units', 'pixels');
            screen = get(groot, 'ScreenSize');
            external = figure('Visible', 'off', 'WindowStyle', 'normal', ...
                'Units', 'pixels', 'Position', [45, 65, 300, 240]);
            test.addTeardown(@() deleteOwned(external));
            externalPosition = external.OuterPosition;
            registry = struct();
            [first, registry] = mdemat.utils.visual.namedFigure(registry, 'one');
            test.addTeardown(@() deleteOwned(first));
            initial = first.OuterPosition;
            [second, registry] = mdemat.utils.visual.namedFigure(registry, 'two');
            test.addTeardown(@() deleteOwned(second));
            test.verifyNotEqual(first.OuterPosition, initial);
            test.verifyNotEqual(first.OuterPosition, second.OuterPosition);
            verifyBounds(test, [first.OuterPosition; second.OuterPosition], screen, 1);
            positions = [first.OuterPosition; second.OuterPosition];
            [reused, registry] = mdemat.utils.visual.namedFigure(registry, 'one');
            test.verifyEqual(reused, first);
            test.verifyEqual([first.OuterPosition; second.OuterPosition], positions, AbsTol=1);
            manual = first.OuterPosition + [13, 17, -20, -10];
            first.OuterPosition = manual;
            manual = first.OuterPosition;
            [third, registry] = mdemat.utils.visual.namedFigure(registry, 'three');
            test.addTeardown(@() deleteOwned(third));
            test.verifyEqual(first.OuterPosition, manual, AbsTol=1);
            test.verifyEqual(external.OuterPosition, externalPosition, AbsTol=1);
            test.verifyNotEqual(second.OuterPosition, third.OuterPosition);
            verifyBounds(test, [second.OuterPosition; third.OuterPosition], screen, 1);
            delete(second);
            [rebuilt, registry] = mdemat.utils.visual.namedFigure(registry, 'two');
            test.addTeardown(@() deleteOwned(rebuilt));
            test.verifyTrue(isgraphics(rebuilt, 'figure'));
            test.verifyFalse(isgraphics(second, 'figure'));
            test.verifyEqual(registry.two, rebuilt);
            verifyBounds(test, rebuilt.OuterPosition, screen, 1);
            test.verifyEqual(first.OuterPosition, manual, AbsTol=1);
            [reused, ~] = mdemat.utils.visual.namedFigure(registry, 'one');
            test.verifyEqual(reused, first);
            test.verifyEqual(first.OuterPosition, manual, AbsTol=1);
            test.verifyEqual(get(groot, 'CurrentFigure'), first);
        end
    end
end

function verifyBounds(test, positions, screen, tolerance)
if nargin < 4, tolerance = 1e-10; end
test.verifyTrue(all(isfinite(positions), 'all'));
test.verifyGreaterThan(positions(:, 3:4), zeros(size(positions, 1), 2));
test.verifyGreaterThanOrEqual(positions(:, 1:2), ...
    repmat(screen(1:2)-tolerance, size(positions, 1), 1));
test.verifyLessThanOrEqual(positions(:, 1:2)+positions(:, 3:4), ...
    repmat(screen(1:2)+screen(3:4)+tolerance, size(positions, 1), 1));
end

function h = drawSamples(ax, ~)
h = plot(ax, [0, 1], [1, 0]);
end

function deleteOwned(fig)
if isgraphics(fig, 'figure'), delete(fig); end
end

function restoreRoot(units, previous)
set(groot, 'Units', units);
if isempty(previous) || isgraphics(previous, 'figure')
    set(groot, 'CurrentFigure', previous);
end
end
