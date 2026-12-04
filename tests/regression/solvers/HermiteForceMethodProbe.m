classdef HermiteForceMethodProbe < mdemat.common.dae.structured.Exrk4Integrator
    % Actual research-method dispatch through the physical force consumer.
    properties (SetAccess=private)
        Calls = 0
    end
    methods
        function obj=HermiteForceMethodProbe(horizon)
            obj@mdemat.common.dae.structured.Exrk4Integrator(horizon);
        end
    end
    methods (Access=protected)
        function U=stage(obj,varargin)
            obj.Calls=obj.Calls+1;
            U=stage@mdemat.common.dae.structured.ExrkIntegrator(obj,varargin{:});
        end
    end
end
