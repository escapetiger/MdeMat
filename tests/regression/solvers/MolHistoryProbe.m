classdef MolHistoryProbe < mdemat.custom.execution.MolScheme
    %MOLHISTORYPROBE Expose the protected temporal-view boundary for regression.
    methods
        function obj = MolHistoryProbe(varargin)
            obj@mdemat.custom.execution.MolScheme(varargin{:});
            obj.completeConstruction('MolHistoryProbe');
        end

        function [values, count] = history(obj, space, dofs, varargin)
            [values, count] = obj.precompute(space, dofs, varargin{:});
        end
    end
end
