classdef CountingMomentElement < mdemat.common.fem.Element
    % A real derived mass-recovery stage, not a forwarding assembly mock.
    properties
        Calls=0
        Scale=2
        FluxDataCalls=0
    end
    methods
        function obj=CountingMomentElement(base)
            obj@mdemat.common.fem.Element(base.Geometry,base.Basis,base.Volume,base.Flux, ...
                representation=base.RepresentationType,mass=base.Mass,design=base.Design);
        end
        function values=solveMoments(obj,moments)
            obj.Calls=obj.Calls+1;
            values=obj.Scale*solveMoments@mdemat.common.fem.Element(obj,moments);
        end
        function data=fluxData(obj,index)
            obj.FluxDataCalls=obj.FluxDataCalls+1;
            data=fluxData@mdemat.common.fem.Element(obj,index);
        end
    end
end
