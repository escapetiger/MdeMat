classdef HistoryHeatRecoveryProbe < mdemat.application.parabolic.HeatSolver
    methods
        function obj=HistoryHeatRecoveryProbe(space)
            obj@mdemat.application.parabolic.HeatSolver(space);
        end
    end
    methods (Access=protected)
        function value=expandSolution(obj,varargin)
            value=expandSolution@mdemat.application.parabolic.HeatSolver(obj,varargin{:});
            % The source-driven endpoint is valid; only the stored zero
            % initial sample is deliberately corrupted by this actual stage.
            if all(value==0,'all'),value(:)=NaN;end
        end
    end
end
