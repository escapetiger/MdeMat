classdef GridLocatorStageProbe < mdemat.common.geometry.GridPointLocator
    properties (SetAccess=private)
        CandidateCalls = 0
        MappingCalls = 0
    end
    methods
        function obj=GridLocatorStageProbe(mesh)
            obj@mdemat.common.geometry.GridPointLocator(mesh);
        end
    end
    methods (Access=protected)
        function cells=candidateCells(obj,point,selection,tolerance,maxCandidates)
            obj.CandidateCalls=obj.CandidateCalls+1;
            cells=candidateCells@mdemat.common.geometry.GridPointLocator(obj,point,selection,tolerance,maxCandidates);
        end
        function [xi,inside]=mapToReference(obj,point,cells,tolerance)
            obj.MappingCalls=obj.MappingCalls+1;
            [xi,inside]=mapToReference@mdemat.common.geometry.GridPointLocator(obj,point,cells,tolerance);
        end
    end
end
