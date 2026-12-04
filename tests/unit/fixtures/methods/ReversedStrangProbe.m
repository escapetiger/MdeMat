classdef ReversedStrangProbe < mdemat.common.splitting.StrangIntegrator
    properties
        ScheduleCalls = 0
    end
    methods
        function obj=ReversedStrangProbe(varargin),obj@mdemat.common.splitting.StrangIntegrator(varargin{:});end
    end
    methods (Access=protected)
        function [indices,starts,steps]=substeps(obj,time,h)
            obj.ScheduleCalls=obj.ScheduleCalls+1;
            indices=[2,1,2];starts=[time,time,time+h/2];steps=[h/2,h,h/2];
        end
    end
end
