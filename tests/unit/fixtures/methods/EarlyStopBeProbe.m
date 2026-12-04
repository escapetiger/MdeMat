classdef EarlyStopBeProbe < mdemat.common.ode.BeIntegrator
    % An actual method specializing the accepted driver, not a synthetic clock.
    methods
        function obj=EarlyStopBeProbe(),obj@mdemat.common.ode.BeIntegrator();end
        function [value,report,continuation]=solve(obj,rhs,initial,interval,varargin)
            [value,report,continuation]=solve@mdemat.common.ode.BeIntegrator( ...
                obj,rhs,initial,interval,varargin{:},maxAcceptedSteps=1);
        end
    end
end
