classdef CountingConservationAssembly < mdemat.custom.dg.ConservationLawAssembly
    properties
        Variant = 1
        ChangeDuringPreparation = false
        CellPreparations = 0
        VolumeCalls = 0
        FacetCalls = 0
        MassCalls = 0
    end
    methods
        function obj=CountingConservationAssembly(space,varargin)
            obj@mdemat.custom.dg.ConservationLawAssembly(space,varargin{:});
        end
    end
    methods (Access=protected)
        function parameters=algorithmParameters(obj),parameters=struct('Variant',obj.Variant);end
        function value=prepareCell(obj,varargin)
            obj.CellPreparations=obj.CellPreparations+1;
            if obj.ChangeDuringPreparation,obj.Variant=obj.Variant+1;end
            value=prepareCell@mdemat.custom.dg.ConservationLawAssembly(obj,varargin{:});
        end
        function [load,source]=assembleVolumeResidual(obj,varargin)
            obj.VolumeCalls=obj.VolumeCalls+1;
            [load,source]=assembleVolumeResidual@mdemat.custom.dg.ConservationLawAssembly(obj,varargin{:});
        end
        function value=evaluateNumericalFlux(obj,varargin)
            obj.FacetCalls=obj.FacetCalls+1;
            value=evaluateNumericalFlux@mdemat.custom.dg.ConservationLawAssembly(obj,varargin{:});
        end
        function value=applyMassInverse(obj,varargin)
            obj.MassCalls=obj.MassCalls+1;
            value=applyMassInverse@mdemat.custom.dg.ConservationLawAssembly(obj,varargin{:});
        end
    end
end
