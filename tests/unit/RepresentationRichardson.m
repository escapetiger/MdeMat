classdef RepresentationRichardson < mdemat.common.integrate.RichardsonIntegrator
    properties (SetAccess=private)
        Calls=0
    end
    methods
        function obj=RepresentationRichardson(rule,varargin)
            obj@mdemat.common.integrate.RichardsonIntegrator(rule,varargin{:});
        end
    end
    methods (Access=protected)
        function value=combineEstimates(obj,estimates)
            obj.Calls=obj.Calls+1;value=combineEstimates@mdemat.common.integrate.RichardsonIntegrator(obj,estimates);
        end
        function value=createCopy(obj)
            value=RepresentationRichardson(obj.Integrators(1).Rule,nLevels=obj.NLevels,errorPowers=obj.ErrorPowers);
        end
    end
end
