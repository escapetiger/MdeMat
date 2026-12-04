classdef NodalExpansionElement < mdemat.common.fem.element.ExpansionElement
    %NODALEXPANSIONELEMENT Concrete tensor nodal DG reference expansion.
    methods
        function obj=NodalExpansionElement(first,second,varargin)
            if isa(first,'mdemat.data.geometry.Geometry')
                args={first,second,varargin{:}};
            else
                data=construct(first,second,varargin{:});
                args={data.Geometry,data.Basis,data.Volume,data.Flux,'representation',data.Representation,'mass',data.Mass,'design',data.Design};
            end
            obj@mdemat.common.fem.element.ExpansionElement(args{:});
            if string(obj.RepresentationType)~="nodal",error('mdemat:fem:ElementFamily','Wrong expansion coordinate representation.');end
        end
    end
    methods (Access=protected)
        function values=sampleFunctionals(~,samples)
            values=samples;
        end
    end
end
function data=construct(nDims,degree)
arguments
    nDims (1,1) double {mustBeFinite,mustBePositive,mustBeInteger}
    degree (1,1) double {mustBeFinite,mustBeNonnegative,mustBeInteger}
end
data=nodalExpansionData(nDims,degree+1);
end
