classdef CountingEllipticAssembly < mdemat.custom.dg.LdgEllipticAssembly
    properties
        CondensationCalls = 0
        Scale = 1
    end
    methods
        function obj=CountingEllipticAssembly(varargin)
            obj@mdemat.custom.dg.LdgEllipticAssembly(varargin{:});
        end
    end
    methods (Access=protected)
        function value=algorithmParameters(obj)
            value=algorithmParameters@mdemat.custom.dg.LdgEllipticAssembly(obj);value.Scale=obj.Scale;
        end
        function A=condense(obj,varargin)
            obj.CondensationCalls=obj.CondensationCalls+1;
            A=obj.Scale*condense@mdemat.custom.dg.LdgEllipticAssembly(obj,varargin{:});
        end
    end
end
