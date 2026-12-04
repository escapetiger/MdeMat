classdef QuasiTimeConsistentFilter < mdemat.common.spm.ModalFilter
    %QUASITIMECONSISTENTFILTER Finite-step damping with mode-dependent power 1-p.
    properties (SetAccess=private)
        TimeScale
    end
    methods
        function obj=QuasiTimeConsistentFilter(options)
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
        function value=logExponentScale(obj,logPower,dt)
            if dt==0
                % A true zero step is identity, even when p rounds to one.
                value=-Inf(size(logPower));
            else
                value=-expm1(logPower)*(log(obj.TimeScale)+log(dt));
            end
        end
    end
end
