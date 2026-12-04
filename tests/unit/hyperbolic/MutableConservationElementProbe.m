classdef MutableConservationElementProbe < mdemat.common.fem.element.ModalElement
    % A declared candidate normalization used to exercise prepared identity.
    properties
        Normalization = 1
    end
    methods
        function obj=MutableConservationElementProbe()
            obj@mdemat.common.fem.element.ModalElement("interval",1);
        end
    end
    methods (Access=protected)
        function [v,g,h]=referenceCandidates(obj,xi,order)
            [v,g,h]=referenceCandidates@mdemat.common.fem.element.ModalElement(obj,xi,order);
            v=obj.Normalization*v;g=obj.Normalization*g;h=obj.Normalization*h;
        end
        function parameters=elementParameters(obj),parameters=struct('Normalization',obj.Normalization);end
    end
end
