classdef SamplingCellGeometryProbe < mdemat.common.fem.Space
    %SAMPLINGCELLGEOMETRYPROBE Observe and specialize the real geometry stage.
    properties
        FailCell = 0
    end
    properties (SetAccess=private)
        Calls = 0
        Displacement
    end
    methods
        function obj=SamplingCellGeometryProbe(mesh,element,displacement)
            obj@mdemat.common.fem.Space(mesh,element);obj.Displacement=displacement;
        end
        function geometry=cellGeometry(obj,cellId)
            obj.Calls=obj.Calls+1;
            if cellId==obj.FailCell,error('mdemat:test:SamplingGeometry','The actual cell geometry stage failed.');end
            geometry=cellGeometry@mdemat.common.fem.Space(obj,cellId);
            geometry.Origin=geometry.Origin+obj.Displacement;
        end
        function resetCalls(obj),obj.Calls=0;end
    end
end
