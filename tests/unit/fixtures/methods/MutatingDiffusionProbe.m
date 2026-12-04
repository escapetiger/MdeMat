classdef MutatingDiffusionProbe < mdemat.custom.dg.EllipticAssembly
    properties (Access=private)
        ChangeOnce = true
    end
    methods
        function obj=MutatingDiffusionProbe(varargin)
            obj@mdemat.custom.dg.EllipticAssembly(varargin{:});
        end
    end
    methods (Access=protected)
        function matrix=condensePair(obj,pair)
            matrix=condensePair@mdemat.custom.dg.EllipticAssembly(obj,pair);
            if obj.ChangeOnce
                obj.ChangeOnce=false;
                obj.Pair.setBcType('dirichlet');
            end
        end
    end
end
