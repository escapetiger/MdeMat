classdef RepresentationBarycentric < mdemat.common.interpolate.BarycentricInterpolator
    properties
        Fail=false
    end
    properties (SetAccess=private)
        Calls=0
    end
    methods
        function obj=RepresentationBarycentric(nodes),obj@mdemat.common.interpolate.BarycentricInterpolator(nodes);end
    end
    methods (Access=protected)
        function rows=interpolationRows(obj,queries)
            obj.Calls=obj.Calls+1;
            if obj.Fail,error('mdemat:test:InterpolationStage','Reject the candidate map.');end
            rows=interpolationRows@mdemat.common.interpolate.BarycentricInterpolator(obj,queries);
        end
    end
end
