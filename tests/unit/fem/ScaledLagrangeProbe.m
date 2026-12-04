classdef ScaledLagrangeProbe < mdemat.common.fem.element.LagrangeElement
    %N_i^s(f)=s*f(x_i), phi_i^s=phi_i/s: a genuine dual-stage variant.
    properties (SetAccess=private)
        Scale
        DofCalls = 0
    end
    methods
        function obj=ScaledLagrangeProbe(scale)
            obj@mdemat.common.fem.element.LagrangeElement("interval",1);
            validateattributes(scale,{'double'},{'scalar','real','finite','positive'});
            obj.Scale=scale;
        end
    end
    methods (Access=protected)
        function values=evaluateDofs(obj,geometry,field,ids)
            obj.DofCalls=obj.DofCalls+1;
            values=obj.Scale*evaluateDofs@mdemat.common.fem.element.LagrangeElement(obj,geometry,field,ids);
        end
        function parameters=elementParameters(obj),parameters=struct('Scale',obj.Scale);end
    end
end
