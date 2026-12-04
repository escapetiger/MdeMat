classdef ScaledLegendreContextProbe < mdemat.data.function.LegendreBasis
    % P_n(2*x), with an optional explicit declaration of its physical measure.
    properties (SetAccess=private)
        DeclaresMathematics (1, 1) logical
    end
    methods
        function obj = ScaledLegendreContextProbe(degree, declares)
            obj@mdemat.data.function.LegendreBasis(degree);
            obj.DeclaresMathematics = declares;
        end
    end
    methods (Access=protected)
        function [a, b, c] = computeCoefficients(obj, degree)
            [a, b, c] = computeCoefficients@mdemat.data.function.LegendreBasis(obj, degree);
            a = 2*a;
        end
        function context = mathematicalContext(obj)
            context = mathematicalContext@mdemat.data.function.OrthogonalPolynomialBasis(obj);
            if obj.DeclaresMathematics
                context.Domain = [-.5, .5]; context.Weight = 'Lebesgue';
                context.IsNormalized = false;
                context.DerivativeSupport = 'analytic recurrence; all nonnegative orders';
                context.MathematicsDeclared = true;
            end
        end
    end
end
