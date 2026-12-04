classdef FigureLayoutProbe < mdemat.custom.execution.SteadyScheme
    %FIGURELAYOUTPROBE Expose observation without introducing a fake PDE solve.
    methods
        function obj=FigureLayoutProbe()
            obj@mdemat.custom.execution.SteadyScheme();
            obj.completeConstruction('FigureLayoutProbe');
        end
        function show(obj,state)
            obj.plot(state);
        end
    end
end
