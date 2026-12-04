classdef DerivativeTargetSpaceProbe < mdemat.common.spm.SpectralSpace
    properties (SetAccess=private)
        Marker
    end
    methods
        function obj=DerivativeTargetSpaceProbe(order,temperature,marker)
            basis=mdemat.data.function.MaxwellHermiteBasis(1,order,temperature);
            projection=mdemat.common.spm.HermiteProjection(1,order,temperature);
            domain=mdemat.data.geometry.Orthotope([-Inf,Inf]);
            obj@mdemat.common.spm.SpectralSpace(basis,domain,struct('Kind','inverse-Maxwellian'),projection,mass=eye(order));
            obj.Marker=marker;
        end
    end
    methods (Access=protected)
        function target=createDerivativeSpace(obj,basis)
            target=DerivativeTargetSpaceProbe(basis.Order,basis.Temperature,obj.Marker);
        end
    end
end
