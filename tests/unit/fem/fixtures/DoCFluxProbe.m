classdef DoCFluxProbe < mdemat.custom.dg.DoublyConservativeLdgAssembly
    properties
        Scale = 1
        FluxCalls = 0
        AuxiliaryRecoveries = 0
    end
    methods
        function obj=DoCFluxProbe(space)
            obj@mdemat.custom.dg.DoublyConservativeLdgAssembly(space);
        end
    end
    methods (Access=protected)
        function value=spatialParameters(obj)
            value=struct('Scale',obj.Scale);
        end
        function value=diffusionFlux(obj,varargin)
            obj.FluxCalls=obj.FluxCalls+1;
            value=obj.Scale*diffusionFlux@mdemat.custom.dg.DoublyConservativeLdgAssembly(obj,varargin{:});
        end
        function value=recoverAuxiliary(obj,varargin)
            obj.AuxiliaryRecoveries=obj.AuxiliaryRecoveries+1;
            value=recoverAuxiliary@mdemat.custom.dg.DoublyConservativeLdgAssembly(obj,varargin{:});
        end
    end
end
