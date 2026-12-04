classdef ScaledAffineSpace < handle
    %SCALEDAFFINESPACE f(X)=sum_j scales(j)*C(j)*phi_j(X)+scales(end)*G.
    %   G is supplied physical samples at X, not an independently defined
    %   global function. Unit scales give the unscaled affine representation.
    properties (SetAccess = private)
        Space
        scales
    end
    properties (Dependent)
        NDofs
        NDims
        NPoints
        Basis
        Domain
        Projection
    end
    methods
        function obj=ScaledAffineSpace(space,scales)
            arguments
                space (1,1) {mustBeA(space,{'mdemat.common.spm.SpectralSpace','mdemat.custom.kinetic.AngularSampleSpace'})}
                scales (:,1) {mustBeNumeric,mustBeFinite}=[]
            end
            obj.Space=space;
            obj.setScales(scales);
        end
        function n=get.NDofs(obj), n=obj.Space.NDofs; end
        function n=get.NDims(obj), n=obj.Space.NDims; end
        function n=get.NPoints(obj), n=obj.Space.NPoints; end
        function value=get.Basis(obj), value=obj.Space.Basis; end
        function value=get.Domain(obj), value=obj.Space.Domain; end
        function value=get.Projection(obj), value=obj.Space.Projection; end
        function obj=setScales(obj,scales)
            arguments
                obj
                scales (:,1) {mustBeNumeric,mustBeFinite}
            end
            assert(isempty(scales) || numel(scales)==obj.NDofs+1, ...
                'mdemat:common:fem:ScaledAffineSpace:InvalidInput', ...
                'Supply one scale per coefficient and one sample-direction scale.');
            if isempty(scales), scales=ones(obj.NDofs+1,1); end
            obj.scales=scales;
        end
        function values=eval(obj,points,coefficients,direction)
            values=obj.Space.eval(points,obj.scales(1:end-1).*coefficients)+obj.scales(end)*direction;
        end
        function direction=direction(obj,values,points,coefficients)
            assert(obj.scales(end)~=0,'mdemat:common:fem:ScaledAffineSpace:ZeroDirectionScale', ...
                'Recovering a sample direction requires a nonzero directional scale.');
            direction=(values-obj.Space.eval(points,obj.scales(1:end-1).*coefficients))/obj.scales(end);
        end
    end
end
