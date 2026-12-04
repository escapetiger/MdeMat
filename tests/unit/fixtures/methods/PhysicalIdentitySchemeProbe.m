classdef PhysicalIdentitySchemeProbe < mdemat.custom.execution.Scheme
    % Deliberately use names that generic serializers used to exclude.
    methods
        function obj=PhysicalIdentitySchemeProbe(varargin)
            obj@mdemat.custom.execution.Scheme(varargin{:});
            obj.completeConstruction('PhysicalIdentitySchemeProbe');
        end
    end
    methods (Access=protected)
        function obj=setup(obj)
            setup@mdemat.custom.execution.Scheme(obj);
            obj.addConfig('components',default=struct('rho',1),validator=@(v)isstruct(v)&&isscalar(v));
            obj.addConfig('analysis',default=2,validator=@(v)isnumeric(v)&&isscalar(v));
        end
    end
end
