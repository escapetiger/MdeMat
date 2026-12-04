classdef PenaltyAssemblyProbe < mdemat.custom.dg.AdjointAssembly
    properties
        PenaltyCalls = 0
    end
    methods
        function obj=PenaltyAssemblyProbe(varargin),obj@mdemat.custom.dg.AdjointAssembly(varargin{:});end
    end
    methods (Access=protected)
        function value=computeInternalFluxPenalty(obj,side,ratio)
            obj.PenaltyCalls=obj.PenaltyCalls+1;
            value=computeInternalFluxPenalty@mdemat.custom.dg.AdjointAssembly(obj,side,ratio);
            value{1,1}=2*value{1,1};
        end
    end
end
