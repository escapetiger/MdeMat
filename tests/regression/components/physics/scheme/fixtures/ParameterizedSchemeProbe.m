classdef ParameterizedSchemeProbe < mdemat.custom.execution.OdeScheme
    % A real leaf parameter must exist before default/derived stages execute.
    properties (SetAccess = private)
        Parameter
        BoundParameter = []
    end
    methods
        function obj = ParameterizedSchemeProbe(parameter, varargin)
            obj@mdemat.custom.execution.OdeScheme(varargin{:});
            obj.Parameter = parameter;
            obj.completeConstruction('ParameterizedSchemeProbe');
        end
    end
    methods (Access = protected)
        function obj = setup(obj)
            setup@mdemat.custom.execution.OdeScheme(obj);
            obj.addConfig('amplitude', default=obj.Parameter, ...
                validator=@(value) isscalar(value) && isnumeric(value) && isfinite(value) && value>0);
        end
        function obj = configure(obj)
            configure@mdemat.custom.execution.OdeScheme(obj);
            obj.setDerived('scaledAmplitude', obj.Parameter*obj.Config.amplitude);
        end
        function bindConfiguredResources(obj)
            bindConfiguredResources@mdemat.custom.execution.OdeScheme(obj);
            obj.BoundParameter = obj.Parameter;
        end
    end
end
