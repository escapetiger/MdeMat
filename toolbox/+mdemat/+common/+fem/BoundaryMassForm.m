classdef BoundaryMassForm < mdemat.common.fem.BilinearForm
    %BOUNDARYMASSFORM Exterior a(v,u)=integral_Gamma trace(v)^* C trace(u).
    %   The bilinear owner still controls assembly, action, constraints,
    %   finite/range validation and publication. Facet quadrature supplies the
    %   physical surface measure, without a second cell determinant factor.
    properties (SetAccess=private)
        Facets
        Trace
    end
    methods
        function obj=BoundaryMassForm(test,trial,options)
            arguments
                test
                trial = test
                options.facets (1,:) double = find(test.Topology.Facets.IsBoundary).'
                options.coefficient = 1
                options.trace (1,1) string {mustBeMember(options.trace,["value","normal","tangential"])} = "value"
                options.quadratureDegree = []
                options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
            end
            obj@mdemat.common.fem.BilinearForm(test,trial,coefficient=options.coefficient, ...
                quadratureDegree=options.quadratureDegree,maxBytes=options.maxBytes);
            obj.Facets=options.facets;obj.Trace=options.trace;
            if any(~isfinite(obj.Facets)|obj.Facets~=fix(obj.Facets)|obj.Facets<1| ...
                    obj.Facets>numel(test.Topology.Facets.IsBoundary))|| ...
                    any(~test.Topology.Facets.IsBoundary(obj.Facets))
                error('mdemat:fem:BoundaryFacet','Boundary forms require exterior facets.');
            end
        end
    end
    methods (Access=protected)
        function ids=selectedUnits(obj),ids=obj.Facets;end
        function kind=unitKind(~),kind="facet";end
        function p=formParameters(obj),p=struct('Trace',obj.Trace,'Facets',obj.Facets);end
        function [xi,w]=buildQuadrature(obj,degree)
            % The actual facet rule also supplies the local workspace size.
            rule=obj.facetRule(obj.Facets(1),degree);r=rule.Boundary;
            xi=r.ReferenceMinus(:,:,1);w=r.Weights(1,:,1);
        end
        function [A,it,iu]=localContribution(obj,facetId,~,~)
            degree=obj.QuadratureDegree;
            if isempty(degree),degree=obj.Test.Element.EmbeddedSuperdegree+obj.Trial.Element.EmbeddedSuperdegree+2;end
            rule=obj.facetRule(facetId,degree);r=rule.Boundary;cellId=r.Cells(1,1);
            geometry=obj.Test.cellGeometry(cellId);geometry.TraceNormals=r.Normals(:,:,1);
            A=obj.localMatrix(geometry,r.ReferenceMinus(:,:,1),r.Weights(1,:,1),cellId);
            it=obj.Test.dofIndices(cellId);iu=obj.Trial.dofIndices(cellId);
        end
        function rule=facetRule(obj,facetId,degree)
            rule=mdemat.common.fem.facetQuadrature(obj.Test,facetId,degree=degree);
        end
        function A=localMatrix(obj,geometry,xi,w,cellId)
            [T,U]=obj.tabulatePair(xi,cellId,0);n=geometry.TraceNormals;
            tv=obj.traceValues(T.Values,n);uv=obj.traceValues(U.Values,n);nv=size(tv,2);
            if size(uv,2)~=nv,error('mdemat:fem:ValueShape','Boundary traces have different component counts.');end
            C=obj.coefficientValues(geometry,xi,nv,cellId,[nv,nv]);
            A=zeros(obj.Test.NLocalDofs,obj.Trial.NLocalDofs,'like',C);
            for q=1:numel(w),A=A+conj(tv(:,:,q))*C(:,:,q)*uv(:,:,q).'*w(q);end
        end
        function V=traceValues(obj,V,n)
            if obj.Trace=="value",return;end
            nl=size(V,1);nv=size(V,2);nq=size(V,3);
            if nv~=size(n,1),error('mdemat:fem:ValueShape','Normal/tangential traces require vector elements.');end
            if obj.Trace=="normal"
                z=zeros(nl,1,nq,'like',V);for q=1:nq,z(:,1,q)=V(:,:,q)*n(:,q);end;V=z;
            else
                for q=1:nq,V(:,:,q)=V(:,:,q)*(eye(nv)-n(:,q)*n(:,q).');end
            end
        end
    end
end
