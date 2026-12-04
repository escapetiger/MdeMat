classdef SamplingGridProbe < mdemat.data.mesh.Grid
    %SAMPLINGGRIDPROBE A real mesh-stage override must retain its displacement.
    properties (SetAccess=private)
        Calls = 0
        Displacement
    end
    methods
        function obj=SamplingGridProbe(axes,displacement)
            obj@mdemat.data.mesh.Grid(axes);obj.Displacement=displacement;
        end
        function values=collocate(obj,nodes,elements)
            obj.Calls=obj.Calls+1;
            values=collocate@mdemat.data.mesh.Grid(obj,nodes,elements);
            values=values+obj.Displacement;
        end
        function resetCalls(obj),obj.Calls=0;end
    end
end
