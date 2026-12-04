classdef ScaledRecurrenceSpaceProbe < mdemat.common.spm.SpectralSpace
    methods
        function obj=ScaledRecurrenceSpaceProbe(n)
            obj@mdemat.common.spm.SpectralSpace(ScaledRecurrenceBasisProbe(n),[],[],[],mass=eye(n+1));
        end
    end
    methods (Access=protected)
        function [D,basis]=coefficientDerivative(obj,alpha)
            [D,~]=mdemat.common.spm.derivativeMatrix(mdemat.data.function.LegendreBasis(obj.Basis.MaxDegree),alpha);
            D=2^alpha(1)*D;basis=obj.Basis;
        end
    end
end
