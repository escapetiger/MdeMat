classdef InvalidHeatRecoveryProbe < mdemat.application.parabolic.HeatSolver
    methods
        function obj=InvalidHeatRecoveryProbe(varargin)
            obj@mdemat.application.parabolic.HeatSolver(varargin{:});
        end
    end
    methods (Access=protected)
        function value=expandSolution(obj,varargin)
            value=expandSolution@mdemat.application.parabolic.HeatSolver(obj,varargin{:});
            value(:)=NaN;
        end
    end
end
