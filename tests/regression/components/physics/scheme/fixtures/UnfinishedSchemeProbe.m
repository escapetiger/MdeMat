classdef UnfinishedSchemeProbe < mdemat.custom.execution.Scheme
    % Deliberately incomplete external descendant: fail at an explicit boundary.
    methods
        function obj = UnfinishedSchemeProbe(varargin)
            obj@mdemat.custom.execution.Scheme(varargin{:});
        end
    end
end
