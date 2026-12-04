classdef DeferredSchemeProbe < mdemat.custom.execution.Scheme
    methods
        function obj = DeferredSchemeProbe(varargin)
            obj@mdemat.custom.execution.Scheme(varargin{:});
            obj.completeConstruction('DeferredSchemeProbe');
        end
        function state = initialize(obj, state)
            obj.validateConfig('initial');
        end
    end
    methods (Access = protected)
        function obj = setup(obj)
            setup@mdemat.custom.execution.Scheme(obj);
            obj.addConfig('initial', default=[], ...
                validator=@(value) isa(value, 'function_handle'));
        end
    end
end
