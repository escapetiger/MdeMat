classdef ReversedGridPointLocator < mdemat.common.geometry.GridPointLocator
    % Real protected-stage specialization with descending candidate records.
    properties (SetAccess=private)
        CandidateCalls = 0
        MappingCalls = 0
        MappingInputs = {}
    end
    properties (Access=private)
        ChunkSize
        BadCandidates
    end
    methods
        function obj = ReversedGridPointLocator(mesh,options)
            arguments
                mesh (1,1) mdemat.data.mesh.Grid
                options.chunkSize (1,1) double {mustBeInteger,mustBePositive} = 2
                options.badCandidates (1,1) logical = false
            end
            obj@mdemat.common.geometry.GridPointLocator(mesh);
            obj.ChunkSize = options.chunkSize;
            obj.BadCandidates = options.badCandidates;
        end
    end
    methods (Access=protected)
        function count = cellBatchSize(obj,~)
            count = obj.ChunkSize;
        end
        function cells = candidateCells(obj,point,selection,tolerance,maxCandidates)
            obj.CandidateCalls = obj.CandidateCalls+1;
            if obj.BadCandidates
                cells = selection(end)+1;
            else
                cells = candidateCells@mdemat.common.geometry.GridPointLocator( ...
                    obj,point,selection,tolerance,maxCandidates);
                cells = flip(reshape(cells,1,[]));
            end
        end
        function [xi,inside] = mapToReference(obj,point,cells,tolerance)
            obj.MappingCalls = obj.MappingCalls+1;
            obj.MappingInputs{end+1} = cells;
            [xi,inside] = mapToReference@mdemat.common.geometry.GridPointLocator( ...
                obj,point,cells,tolerance);
        end
    end
end
