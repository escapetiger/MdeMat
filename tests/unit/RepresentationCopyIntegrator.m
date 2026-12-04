classdef RepresentationCopyIntegrator < mdemat.common.integrate.Integrator
    properties (SetAccess=private)
        Marker
        Calls=0
    end
    methods
        function obj=RepresentationCopyIntegrator(rule,marker)
            obj@mdemat.common.integrate.Integrator(rule);obj.Marker=marker;
        end
        function value=integrate(obj,varargin)
            obj.Calls=obj.Calls+1;value=integrate@mdemat.common.integrate.Integrator(obj,varargin{:});
        end
    end
    methods (Access=protected)
        function parameters=configurationParameters(obj),parameters=struct('Marker',obj.Marker);end
        function value=createCopy(obj),value=RepresentationCopyIntegrator(obj.Rule,obj.Marker);end
    end
end
