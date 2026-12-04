classdef SphereRule < mdemat.common.integrate.IntegrationRule
    % SPHERERULE Integration rule over the sphere.
    %
    %   SphereRule creates multidimensional integration rules on the
    %   sphere. This approach is efficient for integrating functions
    %   that can be separated into products of univariate functions or for
    %   rectangular integration domains.
    %
    % See also:
    %   mdemat.common.integrate.IntegrationRule

    properties (SetAccess = private)
        Coord % car; stdsph angles; cossph uses -cos(zenith), unchanged azimuth
    end

    methods
        function obj = SphereRule(nDims, options)
            % SPHERERULE Construct an instance of SphereRule.
            %
            %   obj = SphereRule(nDims) creates an integration rule
            %   instance that supports up to @a nDims dimensions.

            arguments
                nDims (1, 1) double {mustBeFinite, mustBePositive, mustBeInteger}
                options.coord {mustBeMember(options.coord, ["car", "stdsph", "cossph"])} = "car"
            end
            obj@mdemat.common.integrate.IntegrationRule(nDims);
            obj.Coord = options.coord;
        end
    end

    methods
        function info = measureInfo(obj)
            info = struct('Kind', 'surface', 'Coordinates', char(obj.Coord), ...
                'CompositeSubdivision', false, 'Normalized', false);
        end
    end

    methods (Access=protected)
        function parameters=configurationParameters(obj)
            parameters=struct('Coordinates',char(obj.Coord));
        end
    end

    methods (Abstract, Access = protected)
        % GENERATEIMPL Implementation of integration point generation.
        [X, w] = generateImpl(obj, geometry, np)
    end
end
