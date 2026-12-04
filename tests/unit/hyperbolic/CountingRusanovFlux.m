classdef CountingRusanovFlux < mdemat.custom.dg.RusanovFlux
    properties
        Viscosity = 1
        DissipationCalls = 0
    end
    methods (Access=protected)
        function parameters=algorithmParameters(obj),parameters=struct('Viscosity',obj.Viscosity);end
        function value=dissipation(obj,varargin)
            obj.DissipationCalls=obj.DissipationCalls+1;
            value=obj.Viscosity*dissipation@mdemat.custom.dg.RusanovFlux(obj,varargin{:});
        end
    end
end
