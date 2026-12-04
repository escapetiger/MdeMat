classdef ScaledStiffnessFormProbe < mdemat.common.fem.StiffnessForm
    methods
        function obj=ScaledStiffnessFormProbe(varargin),obj@mdemat.common.fem.StiffnessForm(varargin{:});end
    end
    methods (Access=protected)
        function A=localMatrix(obj,varargin)
            A=2*localMatrix@mdemat.common.fem.StiffnessForm(obj,varargin{:});
        end
    end
end
