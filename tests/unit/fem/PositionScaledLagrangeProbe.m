classdef PositionScaledLagrangeProbe < mdemat.common.fem.element.LagrangeElement
    % Spatially scaled L2 dual, N_i^K=(1+origin_K) N_i; never shared as H1.
    methods
        function obj=PositionScaledLagrangeProbe()
            obj@mdemat.common.fem.element.LagrangeElement("interval",1,conformity="L2");
        end
    end
    methods (Access=protected)
        function values=evaluateDofs(obj,geometry,field,ids)
            values=evaluateDofs@mdemat.common.fem.element.LagrangeElement(obj,geometry,field,ids);
            values=(1+geometry.Origin(1))*values;
        end
    end
end
