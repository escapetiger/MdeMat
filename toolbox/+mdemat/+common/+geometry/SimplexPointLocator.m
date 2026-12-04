classdef SimplexPointLocator < mdemat.common.geometry.PointLocator
    %SIMPLEXPOINTLOCATOR Conservative affine simplex search, dimensions 1--3.
    %   Coordinates/connectivity are value snapshots. Bounded map preparation
    %   avoids rebuilding Jacobians on repeated queries; larger meshes use
    %   bounded on-demand maps without constructing an unbounded search tree.
    properties (Access=private)
        Vertices
        Elements
        Origins = []
        Jacobians = []
        Inverses = []
        Lower = []
        Upper = []
    end
    methods
        function obj=SimplexPointLocator(mesh,options)
            arguments
                mesh (1,1) mdemat.data.mesh.Triangulation
                options.cacheBytes (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 32*1024^2
            end
            d=mesh.NDims;ne=mesh.NElements;
            if ~ismember(d,1:3)
                error('mdemat:geometry:PointLocation','Affine point location supports dimensions one through three.');
            end
            obj.NDims=d;obj.NElements=ne;obj.ReferenceConvention="simplexUnit";
            obj.Vertices=mesh.Vertices;obj.Elements=mesh.Elements;
            bytes=8*ne*(2*d*d+3*d);
            if bytes<=options.cacheBytes
                obj.Origins=zeros(d,ne);obj.Jacobians=zeros(d,d,ne);obj.Inverses=zeros(d,d,ne);
                obj.Lower=zeros(d,ne);obj.Upper=zeros(d,ne);
                for e=1:ne
                    v=obj.Vertices(obj.Elements(e,:),:).';origin=v(:,1);J=v(:,2:end)-origin;
                    obj.Origins(:,e)=origin;obj.Jacobians(:,:,e)=J;obj.Inverses(:,:,e)=J\eye(d);
                    obj.Lower(:,e)=min(v,[],2);obj.Upper(:,e)=max(v,[],2);
                end
                obj.PreparedBytes=bytes;
            end
        end
    end
    methods (Access=protected)
        function cells=candidateCells(obj,point,selection,tolerance,~)
            cells=selection(1):selection(end);
            if isempty(obj.Lower)
                lo=zeros(obj.NDims,numel(cells));hi=lo;
                for k=1:numel(cells)
                    v=obj.Vertices(obj.Elements(cells(k),:),:).';
                    lo(:,k)=min(v,[],2);hi(:,k)=max(v,[],2);
                end
            else
                lo=obj.Lower(:,cells);hi=obj.Upper(:,cells);
            end
            scale=max(abs(lo),abs(hi));
            physicalTolerance=tolerance+2*eps(max(abs(point),scale));
            mask=all(point>=lo-physicalTolerance & point<=hi+physicalTolerance,1);
            cells=cells(mask);
        end
        function [xi,inside]=mapToReference(obj,point,cells,tolerance)
            d=obj.NDims;xi=zeros(d,numel(cells));inside=false(1,numel(cells));
            for k=1:numel(cells)
                e=cells(k);
                if isempty(obj.Origins)
                    v=obj.Vertices(obj.Elements(e,:),:).';origin=v(:,1);J=v(:,2:end)-origin;B=J\eye(d);
                else
                    origin=obj.Origins(:,e);J=obj.Jacobians(:,:,e);B=obj.Inverses(:,:,e);
                end
                value=B*(point-origin);
                mapError=abs(B)*(abs(J)*abs(value)+abs(point-origin));
                referenceTolerance=abs(B)*(tolerance+2*eps(abs(point))+2*eps(abs(origin))) ...
                    +32*d*eps*(1+abs(value)+mapError);
                xi(:,k)=value;
                inside(k)=all(value>=-referenceTolerance)&sum(value)<=1+sum(referenceTolerance);
            end
        end
    end
end
