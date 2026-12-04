classdef ParameterizedSpatialStateProbe < mdemat.custom.execution.SpatialState
    properties (SetAccess=private)
        Parameter
    end
    methods
        function obj=ParameterizedSpatialStateProbe(space,parameter)
            obj@mdemat.custom.execution.SpatialState(space);obj.Parameter=parameter;
        end
        function record=snapshot(obj,varargin)
            record=snapshot@mdemat.custom.execution.SpatialState(obj,varargin{:});
            record.parameters.specialization=obj.Parameter;
        end
    end
end
