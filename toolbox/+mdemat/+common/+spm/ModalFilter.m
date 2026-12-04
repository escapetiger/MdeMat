classdef (Abstract) ModalFilter < handle
    %MODALFILTER Immutable modal damping configuration and actual method stage.
    % sigma=exp(-Beta*p*s), p=((mode-1)/count)^Gamma, above Cutoff.
    % Concrete logExponentScale(log(p),dt) supplies log(s). The complete
    % damping exponent is accumulated in log space so finite factors can
    % compensate without intermediate scale*dt underflow or overflow.
    properties (SetAccess=private)
        Beta
        Gamma
        Cutoff
    end
    methods
        function obj=ModalFilter(options)
            arguments
                options.beta (1,1) double {mustBeReal,mustBeFinite,mustBePositive}=36
                options.gamma (1,1) double {mustBeReal,mustBeFinite,mustBePositive}=36
                options.cutoff (1,1) double {mustBeReal,mustBeFinite,mustBePositive}=2/3
            end
            if options.cutoff>1,error('mdemat:plasma:FilterModes','cutoff must be in (0,1].');end
            obj.Beta=options.beta;obj.Gamma=options.gamma;obj.Cutoff=options.cutoff;
        end
        function sigma=weights(obj,count,dt,options)
            arguments
                obj
                count (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive}
                dt (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
                options.modes double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive}=1:count
            end
            if ~isvector(options.modes)||any(options.modes>count,'all')
                error('mdemat:plasma:FilterModes','Modes must be in 1:count.');
            end
            eta=(reshape(options.modes,1,[])-1)/count;
            logPower=obj.Gamma*log(eta);
            logScale=obj.logExponentScale(logPower,dt);
            if ~isnumeric(logScale)||~isreal(logScale)|| ...
                    ~(isscalar(logScale)||isequal(size(logScale),size(logPower)))||any(isnan(logScale),'all')
                error('mdemat:spm:FilterScale','The method requires real scalar or modewise log scales, without NaN.');
            end
            sigma=ones(size(logPower));active=eta>obj.Cutoff;
            if isscalar(logScale),logDamping=log(obj.Beta)+logPower(active)+logScale;
            else,logDamping=log(obj.Beta)+logPower(active)+logScale(active);end
            sigma(active)=exp(-exp(logDamping));
            if any(~isfinite(sigma),'all'),error('mdemat:spm:FilterRange','Filter weights are not finite.');end
        end
    end
    methods (Abstract,Access=protected)
        logScale=logExponentScale(obj,logPower,dt)
    end
end
