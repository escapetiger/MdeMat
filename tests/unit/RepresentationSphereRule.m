classdef RepresentationSphereRule < mdemat.common.integrate.GaussTrapezoidalRule
    properties (SetAccess=private)
        Calls=0
        ZenithCalls=0
    end
    methods
        function obj=RepresentationSphereRule(dimensions)
            if nargin<1,dimensions=2;end
            obj@mdemat.common.integrate.GaussTrapezoidalRule(dimensions,coord="car");
        end
    end
    methods (Access=protected)
        function [nodes,weights]=zenithRule(obj,count,alpha)
            obj.ZenithCalls=obj.ZenithCalls+1;
            [nodes,weights]=zenithRule@mdemat.common.integrate.GaussTrapezoidalRule(obj,count,alpha);
        end
        function value=createCopy(obj),value=RepresentationSphereRule(obj.NDims);end
        function [nodes,weights]=azimuthRule(obj,count)
            obj.Calls=obj.Calls+1;
            [nodes,weights]=azimuthRule@mdemat.common.integrate.GaussTrapezoidalRule(obj,count);
            nodes=mod(nodes+.125,2*pi);
        end
    end
end
