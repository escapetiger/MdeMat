classdef MacroStateProbe < mdemat.application.radiation.MacroMicroState
    properties (SetAccess=private)
        Parameter = 7
    end
    methods
        function obj=MacroStateProbe(varargin),obj@mdemat.application.radiation.MacroMicroState(varargin{:});end
        function record=snapshot(obj,varargin)
            record=snapshot@mdemat.application.radiation.MacroMicroState(obj,varargin{:});
            record.parameters.specialization=obj.Parameter;
        end
    end
end
