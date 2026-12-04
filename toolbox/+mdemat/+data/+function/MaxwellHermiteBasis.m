classdef MaxwellHermiteBasis < mdemat.data.function.Product
    %MAXWELLHERMITEBASIS Physical modes M_T(v) h_alpha(v/sqrt(T)).
    %   h_n=He_n/sqrt(n!) and M_T is the centered normal density with
    %   covariance T*I. The genuine polynomial/density factors remain Lhs
    %   and Rhs; evaluation fuses them before either factor loses range.
    properties (SetAccess = private)
        Order
        Temperature
    end
    methods
        function obj = MaxwellHermiteBasis(nDims, order, temperature)
            arguments
                nDims (1,1) double {mustBeFinite,mustBeInteger,mustBePositive}
                order (1,1) double {mustBeFinite,mustBeInteger,mustBePositive}
                temperature (1,1) double {mustBeFinite,mustBeReal,mustBePositive} = 1
            end
            polynomial = mdemat.data.function.HermiteBasis(order-1,isNormalized=true);
            mapped = mdemat.data.function.Composition(polynomial, ...
                mdemat.data.function.Linear(1/sqrt(temperature)));
            factors = repmat({mapped},1,nDims);
            polynomial = mdemat.data.function.SeparableFunction(factors=factors,pattern='Q');
            density = mdemat.data.function.Maxwellian(nDims,temperature=temperature);
            obj@mdemat.data.function.Product(polynomial,density);
            obj.Order = order;
            obj.Temperature = temperature;
        end
    end
    methods (Access = protected)
        function values = evalImpl(obj, points)
            values = obj.evaluateModes(points,zeros(1,obj.NDims));
        end
        function values = diffImpl(obj, points, order)
            values = obj.evaluateModes(points,order);
        end
    end
    methods (Access = private)
        function values = evaluateModes(obj, points, derivative)
            modes = obj.Lhs.ModeIndices;
            values = ones(obj.NCodims,size(points,2));
            basis = mdemat.data.function.HermiteBasis(obj.Order-1,isNormalized=true);
            for axis = 1:obj.NDims
                shift = derivative(axis);
                samples = basis.maxwellValues(points(axis,:),obj.Temperature,derivativeOrder=shift);
                values = values.*samples(modes(:,axis),:);
            end
            assert(all(isfinite(values),'all'), 'mdemat:fem:HermiteValueRange', ...
                'The requested physical Hermite values exceed the finite output range.');
        end
    end
end
