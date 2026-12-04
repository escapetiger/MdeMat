classdef EulerMomentProbe < mdemat.common.lowrank.EulerRetractionIntegrator
    properties (SetAccess=private)
        CorrectionCalls = 0
    end
    methods
        function obj=EulerMomentProbe(varargin)
            obj@mdemat.common.lowrank.EulerRetractionIntegrator(varargin{:});
        end
    end
    methods (Access=protected)
        function [field,change]=correctMoment(obj,field,target,tolerance)
            obj.CorrectionCalls=obj.CorrectionCalls+1;
            [field,change]=correctMoment@mdemat.common.lowrank.EulerRetractionIntegrator(obj,field,target,tolerance);
        end
    end
end
