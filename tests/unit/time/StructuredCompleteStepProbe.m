classdef StructuredCompleteStepProbe < mdemat.common.dae.structured.BeIntegrator
    % A dedicated method can replace a complete formula inside owner protection.
    properties (SetAccess=private)
        Calls = 0
    end
    methods
        function obj=StructuredCompleteStepProbe(),obj@mdemat.common.dae.structured.BeIntegrator(.5);end
    end
    methods (Access=protected)
        function value=computeStep(obj,varargin)
            obj.Calls=obj.Calls+1;
            value=computeStep@mdemat.common.dae.structured.BeIntegrator(obj,varargin{:});
            value=2*value;
        end
    end
end
