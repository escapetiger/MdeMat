function positions = figurePositions(count, screen, options)
%FIGUREPOSITIONS Arrange bounded window rectangles in a monitor.
%   P=figurePositions(N,[left,bottom,width,height]) returns N pixel rectangles.
%   The occupied rows are centered vertically; every row, including a partial
%   final row, is centered horizontally. Negative monitor origins are valid.
%   size is the preferred rectangle size. For actual windows, apply these
%   rectangles to OuterPosition, so the window decorations stay on screen.
%   minimumSize keeps tiled windows readable; excess windows occupy bounded
%   cascade layers over the same tiles. The default [1,1] retains exact
%   geometric packing, including synthetic tiny-screen calculations.
%   This pure calculation does not query or modify graphics root state.
arguments
    count (1, 1) double {mustBeReal, mustBePositive, mustBeInteger, mustBeFinite}
    screen (1, 4) double {mustBeReal, mustBeFinite}
    options.size (1, 2) double {mustBeReal, mustBeFinite, mustBePositive} = [560, 420]
    options.minimumSize (1, 2) double {mustBeReal, mustBeFinite, mustBePositive} = [1, 1]
    options.gap (1, 1) double {mustBeReal, mustBeFinite, mustBeNonnegative} = 20
    options.margin (1, 1) double {mustBeReal, mustBeFinite, mustBeNonnegative} = 60
end
if any(screen(3:4) <= 0)
    error('mdemat:tools:visual:InvalidScreen', 'Monitor dimensions must be positive.');
end
columns = ceil(sqrt(count));
rows = ceil(count / columns);
boundedCascade = any(options.minimumSize > 1);
if count > flintmax || ~boundedCascade && (columns > screen(3) || rows > screen(4))
    error('mdemat:tools:visual:FigureBudgetExceeded', ...
        'The monitor cannot hold the requested positive-sized windows.');
end
tiles = count;
if boundedCascade
    minimum = min(options.minimumSize, screen(3:4));
    margin = min([options.margin, (screen(3:4)-minimum)/2]);
    gap = min(options.gap, margin);
    capacity = max(1, floor((screen(3:4)-2*margin+gap)./(minimum+gap)));
    tiles = min(count, prod(capacity));
    columns = min(capacity(1), max(ceil(sqrt(tiles)), ceil(tiles/capacity(2))));
    rows = ceil(tiles/columns);
end
if ~boundedCascade
    margin = min([options.margin, (screen(3)-columns)/(columns+1), ...
        (screen(4)-rows)/(rows+1)]);
    gap = min(options.gap, margin);
end
preferred = max(options.size, options.minimumSize);
width = min(preferred(1), (screen(3)-2*margin-(columns-1)*gap)/columns);
height = min(preferred(2), (screen(4)-2*margin-(rows-1)*gap)/rows);
groupHeight = rows*height+(rows-1)*gap;
top = screen(2)+(screen(4)+groupHeight)/2;
positions = zeros(tiles, 4);
for row = 1:rows
    first = (row-1)*columns+1;
    filled = min(columns, tiles-first+1);
    rowWidth = filled*width+(filled-1)*gap;
    left = screen(1)+(screen(3)-rowWidth)/2;
    indices = first:first+filled-1;
    positions(indices, 1) = left+(0:filled-1).'*(width+gap);
    positions(indices, 2) = top-row*height-(row-1)*gap;
    positions(indices, 3:4) = repmat([width, height], filled, 1);
end
if tiles < count
    indices = (0:count-1).';
    layer = mod(floor(indices/tiles), 5);
    shift = layer*min(12, margin/5);
    positions = positions(mod(indices, tiles)+1, :);
    positions(:, 1:2) = positions(:, 1:2)+[shift, -shift];
end
end
