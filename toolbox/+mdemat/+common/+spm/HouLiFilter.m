classdef HouLiFilter < mdemat.common.spm.ModalFilter
    %HOULIFILTER Per-step exponential filter, also active when dt=0.
    methods
        function obj=HouLiFilter(varargin)
            obj@mdemat.common.spm.ModalFilter(varargin{:});
        end
    end
    methods (Access=protected)
        function value=logExponentScale(~,~,~),value=0;end
    end
end
