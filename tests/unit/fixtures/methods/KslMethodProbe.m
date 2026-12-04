classdef KslMethodProbe < mdemat.common.lowrank.KslIntegrator
    properties (SetAccess=private)
        SCalls = 0
    end
    methods (Access=protected)
        function value=advanceS(obj,varargin)
            obj.SCalls=obj.SCalls+1;
            value=advanceS@mdemat.common.lowrank.KslIntegrator(obj,varargin{:});
        end
    end
end
