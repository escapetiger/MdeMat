classdef ScaledRecurrenceBasisProbe < mdemat.data.function.LegendreBasis
    % Basis P_n(2*x), whose coefficient derivative is twice the parent map.
    methods
        function obj=ScaledRecurrenceBasisProbe(n),obj@mdemat.data.function.LegendreBasis(n);end
    end
    methods (Access=protected)
        function [a,b,c]=computeCoefficients(obj,n)
            [a,b,c]=computeCoefficients@mdemat.data.function.LegendreBasis(obj,n);a=2*a;
        end
    end
end
