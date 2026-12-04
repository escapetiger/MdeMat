classdef ConstructorResetProbe < mdemat.common.dae.structured.BeIntegrator
    properties (SetAccess=private)
        Parameter = []
        Resets = 0
    end
    methods
        function obj=ConstructorResetProbe()
            obj@mdemat.common.dae.structured.BeIntegrator(.5);
            obj.Parameter=7;
        end
        function obj=reset(obj,varargin)
            assert(isequal(obj.Parameter,7),'mdemat:test:PrematureReset','A base constructor dispatched into an unfinished leaf.');
            obj.Resets=obj.Resets+1;
            reset@mdemat.common.dae.structured.BeIntegrator(obj,varargin{:});
        end
    end
end
