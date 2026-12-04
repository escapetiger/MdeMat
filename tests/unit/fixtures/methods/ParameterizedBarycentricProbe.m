classdef ParameterizedBarycentricProbe < mdemat.common.interpolate.BarycentricInterpolator
    properties
        Scale = 1
        MutateDuringRows = false
        ClearDuringRows = false
    end
    methods
        function obj=ParameterizedBarycentricProbe(nodes),obj@mdemat.common.interpolate.BarycentricInterpolator(nodes);end
    end
    methods (Access=protected)
        function parameters=mapParameters(obj),parameters=struct('Scale',obj.Scale);end
        function rows=interpolationRows(obj,queries)
            if obj.ClearDuringRows,obj.clearMap();end
            if obj.MutateDuringRows,obj.Scale=2*obj.Scale;end
            rows=obj.Scale*interpolationRows@mdemat.common.interpolate.BarycentricInterpolator(obj,queries);
        end
    end
end
