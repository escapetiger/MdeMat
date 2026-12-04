classdef ClippingAssemblyProbe < mdemat.custom.sldg.SemiLagrangianAssembly
    properties
        Reject = false
    end
    methods
        function obj=ClippingAssemblyProbe(varargin),obj@mdemat.custom.sldg.SemiLagrangianAssembly(varargin{:});end
    end
    methods (Access=protected)
        function value=assembleMatrixPeriodic(obj)
            value=assembleMatrixPeriodic@mdemat.custom.sldg.SemiLagrangianAssembly(obj);
            if obj.Reject,error('mdemat:test:ClippingFailure','Reject candidate after clipping.');end
        end
    end
end
