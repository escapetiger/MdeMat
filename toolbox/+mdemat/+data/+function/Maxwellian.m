classdef Maxwellian < mdemat.data.function.Function
    %MAXWELLIAN Normal density with mean Center and covariance Temperature*I.
    %   f(x) = exp(-d/2*(log(2*pi)+log(T)) - |(x-Center)/sqrt(T)|^2/2).
    %   Log normalization avoids overflow of the intermediate product 2*pi*T.
    properties (SetAccess = private)
        Temperature
        Center
    end
    methods
        function obj = Maxwellian(nDims, options)
            arguments
                nDims (1, 1) double {mustBeFinite, mustBePositive, mustBeInteger}
                options.temperature (1, 1) double {mustBeReal, mustBeFinite, mustBePositive} = 1
                options.center (:, 1) {mustBeNumeric, mustBeFloat, mustBeReal, mustBeFinite} = zeros(nDims, 1)
            end
            assert(numel(options.center) == nDims, 'MdeMat:Maxwellian:InvalidCenter', ...
                'The center must contain one coordinate per dimension.');
            obj@mdemat.data.function.Function(nDims=nDims, nCodims=1);
            obj.Temperature = options.temperature;
            obj.Center = options.center;
        end
    end
    methods (Access = protected)
        function values = evalImpl(obj, points)
            [~, logValues] = obj.normalizedPoints(points);
            values = exp(logValues);
        end
        function values = diffImpl(obj, points, order)
            assert(sum(order) == 1, 'MdeMat:Maxwellian:UnsupportedDerivative', ...
                'Only first partial derivatives are supported.');
            [standard, logValues] = obj.normalizedPoints(points);
            coordinate = standard(find(order, 1), :);
            logMagnitude = logValues + log(abs(coordinate)) - 0.5*log(obj.Temperature);
            values = -sign(coordinate).*exp(logMagnitude);
            values(isinf(logValues) & logValues < 0) = 0;
        end
    end
    methods (Access = private)
        function [standard, logValues] = normalizedPoints(obj, points)
            assert(isreal(points) && all(isfinite(points(:))), ...
                'MdeMat:Maxwellian:InvalidPoints', 'Maxwellian points must be finite and real.');
            scale = sqrt(obj.Temperature);
            difference = points-obj.Center;
            standard = difference/scale;
            % Subtraction may overflow even when the standardized distance
            % is representable. Preserve accurate near-center subtraction.
            overflow = isinf(difference);
            if any(overflow, 'all') && scale > 1
                divided = points/scale - obj.Center/scale;
                standard(overflow) = divided(overflow);
            end
            logValues = -0.5*obj.NDims*(log(2*pi)+log(obj.Temperature)) ...
                - 0.5*sum(standard.^2, 1);
        end
    end
end
