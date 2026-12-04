classdef GridPointLocator < mdemat.common.geometry.PointLocator
    %GRIDPOINTLOCATOR Axis lookup on a snapshot of tensor-product geometry.
    %   Grid reference coordinates are centered: [-1/2,1/2]^d. Proven affine
    %   axes retain their original spacing instead of rounded vertex deltas.
    properties (Access=private)
        Axes
        AffineAxes
        Resolution
        Indexer
    end
    methods
        function obj=GridPointLocator(mesh)
            arguments
                mesh (1,1) mdemat.data.mesh.Grid
            end
            if ~ismember(mesh.NDims,1:3)
                error('mdemat:geometry:PointLocation','Affine point location supports dimensions one through three.');
            end
            obj.NDims=mesh.NDims;obj.NElements=mesh.NElements;
            obj.ReferenceConvention="gridCentered";
            obj.AffineAxes=mesh.AffineAxes;
            if isempty(obj.AffineAxes),obj.Axes=mesh.Vertices;else,obj.Axes={};end
            obj.Resolution=mesh.Resolution;
            obj.Indexer=mdemat.data.index.MultiIndexer(shape=obj.Resolution);
        end
    end
    methods (Access=protected)
        function value=cellBatchSize(obj,~)
            % Axis lookup neither scans all cells nor materializes their IDs.
            value=max(1,obj.NElements);
        end
        function cells=candidateCells(obj,point,selection,tolerance,maxCandidates)
            choices=cell(1,obj.NDims);
            for a=1:obj.NDims
                x=point(a);
                if ~isempty(obj.AffineAxes)
                    axis=obj.AffineAxes(a);h=axis.Spacing;
                    tol=tolerance+2*eps(max(abs([x,axis.Lower])));
                    if x<axis.Lower-tol||x>axis.Upper+tol,cells=[];return;end
                    z=(x-axis.Lower)/h;delta=tol/h+16*eps*max(1,abs(z));
                    lo=max(1,ceil(z-delta));hi=min(obj.Resolution(a),floor(z+1+delta));
                else
                    axis=obj.Axes{a};tol=tolerance+2*eps(abs(x));
                    lo=max(1,lowerBound(axis,x-tol)-1);hi=min(obj.Resolution(a),upperBound(axis,x+tol)-1);
                end
                if hi<lo,cells=[];return;end
                choices{a}=lo:hi;
            end
            counts=cellfun(@numel,choices);n=prod(counts);
            if n>maxCandidates
                error('mdemat:geometry:PointLocationBudget','All point-cell incidences exceed maxBytes; reduce the query batch.');
            end
            multi=zeros(n,obj.NDims);stride=1;
            for a=1:obj.NDims
                ids=mod(floor((0:n-1).'/stride),counts(a))+1;
                multi(:,a)=reshape(choices{a}(ids),[],1);stride=stride*counts(a);
            end
            cells=obj.Indexer.multiToLinear(multi);
            cells=cells(cells>=selection(1)&cells<=selection(end));
        end
        function [xi,inside]=mapToReference(obj,point,cells,tolerance)
            indices=obj.Indexer.linearToMulti(cells);n=numel(cells);
            xi=zeros(obj.NDims,n);inside=false(1,n);
            for k=1:n
                origin=zeros(obj.NDims,1);h=origin;
                for a=1:obj.NDims
                    if ~isempty(obj.AffineAxes)
                        axis=obj.AffineAxes(a);h(a)=axis.Spacing;
                        origin(a)=axis.Lower+(indices(k,a)-0.5)*h(a);
                    else
                        axis=obj.Axes{a};j=indices(k,a);h(a)=axis(j+1)-axis(j);
                        origin(a)=axis(j)/2+axis(j+1)/2;
                    end
                end
                inverse=1./h;
                if all(isfinite(inverse))
                    J=diag(h);B=diag(inverse);value=B*(point-origin);
                    roundoff=abs(B)*(tolerance+2*eps(abs(point))+2*eps(abs(origin))) ...
                        +32*obj.NDims*eps*(1+abs(value)+abs(B)*(abs(J)*abs(value)+abs(point-origin)));
                else
                    % A positive subnormal spacing can have an infinite
                    % reciprocal although its normalized displacement fits.
                    % Divide componentwise; diagonal Inf*0 is not a map.
                    delta=point-origin;value=delta./h;
                    mapError=abs(value)+abs(delta)./h;
                    roundoff=(tolerance+2*eps(abs(point))+2*eps(abs(origin)))./h ...
                        +32*obj.NDims*eps*(1+abs(value)+mapError);
                end
                xi(:,k)=value;inside(k)=all(abs(value)<=0.5+roundoff);
            end
        end
    end
end

function index=lowerBound(axis,value)
lo=1;hi=numel(axis)+1;
while lo<hi
    mid=floor((lo+hi)/2);
    if mid<=numel(axis)&&axis(mid)<value,lo=mid+1;else,hi=mid;end
end
index=lo;
end
function index=upperBound(axis,value)
lo=1;hi=numel(axis)+1;
while lo<hi
    mid=floor((lo+hi)/2);
    if mid<=numel(axis)&&axis(mid)<=value,lo=mid+1;else,hi=mid;end
end
index=lo;
end
