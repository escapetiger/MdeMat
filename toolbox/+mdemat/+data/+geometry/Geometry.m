classdef (Abstract) Geometry
    % GEOMETRY Small value interface for a Euclidean domain or surface.
    %   Single/double coordinates have NDims rows; subsequent dimensions are sample axes.
    %   Predicates preserve those axes with a singleton first dimension.
    %   Calculus uses the stored double geometry; single inputs are promoted
    %   exactly. Integer coordinates require an explicit caller conversion.
    properties (SetAccess = protected)
        NDims
    end
    methods

        function obj = Geometry(nDims)
            arguments
                nDims (1, 1) double {mustBeInteger, mustBePositive}
            end
            obj.NDims = nDims;
        end

    end
    methods (Abstract)
        m = magnitude(obj)
        tf = isInside(obj, x)
        tf = isOnBoundary(obj, x)
    end
    methods (Access = protected)

        function [x, shape] = pointBatch(obj, x, dimension)
            if nargin < 3
                dimension = obj.NDims;
            end
            owner = regexp(class(obj), '[^.]+$', 'match', 'once');
            assert(isfloat(x) && isreal(x) && all(isfinite(x), 'all'), ...
                   ['mdemat:data:geometry:' owner ':InvalidInput'], ...
                   'Coordinates must be finite real single/double values.');
            assert(size(x, 1) == dimension, ...
                   ['mdemat:data:geometry:' owner ':DimensionMismatch'], ...
                   'Coordinates require %d rows.', dimension);
            shape = size(x);
            x = double(reshape(x, dimension, []));
        end

    end
end
