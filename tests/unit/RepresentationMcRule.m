classdef RepresentationMcRule < mdemat.common.integrate.MonteCarloOrthotopeRule
    properties (SetAccess=private)
        Calls=0
    end
    properties (Access=private)
        Bias
    end
    methods
        function obj=RepresentationMcRule(bias)
            obj@mdemat.common.integrate.MonteCarloOrthotopeRule(2,seed=7);obj.Bias=bias;
        end
    end
    methods (Access=protected)
        function value=createCopy(obj),value=RepresentationMcRule(obj.Bias);end
        function unit=sampleUnitAxis(obj,~,count),obj.Calls=obj.Calls+1;unit=obj.Bias*ones(1,count);end
        function p=configurationParameters(obj)
            p=configurationParameters@mdemat.common.integrate.MonteCarloOrthotopeRule(obj);p.Bias=obj.Bias;
        end
    end
end
