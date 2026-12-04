classdef ModalExpansionElement < mdemat.common.fem.element.ExpansionElement
    %MODALEXPANSIONELEMENT Concrete tensor modal DG reference expansion.
    methods
        function obj=ModalExpansionElement(first,second,varargin)
            if isa(first,'mdemat.data.geometry.Geometry')
                args={first,second,varargin{:}};
            else
                data=construct(first,second,varargin{:});
                args={data.Geometry,data.Basis,data.Volume,data.Flux,'representation',data.Representation,'mass',data.Mass,'design',data.Design};
            end
            obj@mdemat.common.fem.element.ExpansionElement(args{:});
            if string(obj.RepresentationType)~="modal",error('mdemat:fem:ElementFamily','Wrong expansion coordinate representation.');end
        end
    end
    methods (Access=protected)
        function values=sampleFunctionals(obj,samples)
            values=obj.sampleMoments(samples);
        end
    end
end
function data=construct(nDims,degree,options)
arguments
    nDims (1,1) double {mustBeFinite,mustBePositive,mustBeInteger}
    degree (1,1) double {mustBeFinite,mustBeNonnegative,mustBeInteger}
                options.pattern (1,1) string {mustBeMember(options.pattern,["P","Q"])} = "Q"
end
data=modalExpansionData(nDims,degree+1,pattern=options.pattern);
end
