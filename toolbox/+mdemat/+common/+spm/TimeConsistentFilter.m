classdef TimeConsistentFilter < mdemat.common.spm.ModalFilter
    %TIMECONSISTENTFILTER Exponential semigroup: weights(h/n).^n=weights(h).
    properties (SetAccess=private)
        TimeScale
    end
    methods
        function obj=TimeConsistentFilter(options)
            arguments
                options.beta (1,1) double {mustBeReal,mustBeFinite,mustBePositive}=36
                options.gamma (1,1) double {mustBeReal,mustBeFinite,mustBePositive}=36
                options.cutoff (1,1) double {mustBeReal,mustBeFinite,mustBePositive}=2/3
                options.timeScale (1,1) double {mustBeReal,mustBeFinite,mustBePositive}=1
            end
            obj@mdemat.common.spm.ModalFilter(beta=options.beta,gamma=options.gamma,cutoff=options.cutoff);
            obj.TimeScale=options.timeScale;
        end
    end
    methods (Access=protected)
        function value=logExponentScale(obj,~,dt),value=log(obj.TimeScale)+log(dt);end
    end
end
