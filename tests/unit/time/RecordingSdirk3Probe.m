classdef RecordingSdirk3Probe < mdemat.common.ode.Sdirk3Integrator
    properties (SetAccess=private)
        Calls = 0
    end
    methods (Access=protected)
        function [Y,k,cache,report]=stage(obj,varargin)
            obj.Calls=obj.Calls+1;
            [Y,k,cache,report]=stage@mdemat.common.ode.DirkIntegrator(obj,varargin{:});
        end
    end
end
