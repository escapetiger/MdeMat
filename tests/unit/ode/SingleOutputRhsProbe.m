classdef SingleOutputRhsProbe < mdemat.common.ode.BeIntegrator
    properties (SetAccess=private)
        Calls = 0
    end
    methods (Access=protected)
        function value=rhs(obj,varargin)
            obj.Calls=obj.Calls+1;value=rhs@mdemat.common.ode.OdeIntegrator(obj,varargin{:});
        end
    end
end
