classdef TableLegendreDerivative < mdemat.data.function.LegendreBasis
    methods
        function obj=TableLegendreDerivative(n,varargin)
            obj@mdemat.data.function.LegendreBasis(n,varargin{:});
        end
    end
    methods (Access=protected)
        function values = diffImpl(obj, points, order)
            % Differentiate the three-term recurrence analytically. The
            % Leibniz term is r*a*P_n^(r-1), including at interval endpoints.
            derivative = order(1);
            if derivative > obj.MaxDegree
                values = zeros(obj.NCodims, size(points, 2));
                return;
            end
            table = zeros(obj.NCodims, size(points, 2), derivative+1);
            table(1, :, 1) = obj.first(points);
            for degree = 0:obj.MaxDegree-1
                [a, b, c] = obj.computeCoefficients(degree);
                for r = 0:min(derivative, degree+1)
                    value = (a*points+b).*table(degree+1, :, r+1);
                    if degree > 0, value = value+c*table(degree, :, r+1); end
                    if r > 0, value = value+r*a*table(degree+1, :, r); end
                    table(degree+2, :, r+1) = value;
                end
            end
            values = table(:, :, derivative+1);
        end

    end
end
