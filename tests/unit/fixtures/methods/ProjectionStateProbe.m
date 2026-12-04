classdef ProjectionStateProbe < mdemat.application.radiation.MacroMicroState
    properties (SetAccess=private)
        ProjectionScale = 2
    end
    methods
        function obj=ProjectionStateProbe(varargin)
            obj@mdemat.application.radiation.MacroMicroState(varargin{:});
        end
        function value=macroImpl(obj)
            value=obj.ProjectionScale*macroImpl@mdemat.application.radiation.MacroMicroState(obj);
        end
    end
end
