classdef (Abstract) PointLocator < handle
    %POINTLOCATOR All closed-cell incidences on an immutable affine geometry.
    %   Concrete locators prepare geometry once. LOCATE returns the same CSR
    %   record as locatePoints; boundary points may belong to multiple cells.
    %   maxBytes bounds additional caches, query workspace and result storage,
    %   excluding the caller's input coordinates and shared geometry arrays.
    properties (SetAccess=protected)
        NDims
        NElements
        ReferenceConvention
        PreparedBytes = 0
    end
    methods
        function location=locate(obj,X,options)
            arguments
                obj
                X double {mustBeReal,mustBeFinite}
                options.tolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 0
                options.batchSize (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 1024
                options.maxBytes (1,1) double {mustBePositive,mustBeFinite} = 128*1024^2
            end
            d=obj.NDims;np=size(X,2);
            if ~ismatrix(X)||size(X,1)~=d
                error('mdemat:geometry:PointLocation','Coordinates must be a finite d-by-N matrix.');
            end
            batch=min(options.batchSize,max(1,floor(options.maxBytes/(512*max(1,d)))));
            baseBytes=obj.PreparedBytes+32*np+128*d*batch;
            if baseBytes>options.maxBytes
                error('mdemat:geometry:PointLocationBudget','Prepared cache, output offsets and query workspace exceed maxBytes.');
            end
            maxInc=floor((options.maxBytes-baseBytes)/(16*(d+8)));
            capacity=min(maxInc,max(16,min(np,1024)));
            pointIds=zeros(1,capacity);cellIds=pointIds;reference=zeros(d,capacity);used=0;
            % Cell batches bound candidate memory even for coincident cells.
            cellBatch=obj.cellBatchSize(batch);
            for p=1:np
                for first=1:cellBatch:obj.NElements
                    selection=[first,min(obj.NElements,first+cellBatch-1)];
                    candidates=obj.candidateCells(X(:,p),selection,options.tolerance,maxInc-used);
                    if isempty(candidates),continue;end
                    if ~isnumeric(candidates)||~isvector(candidates)|| ...
                            any(~isfinite(candidates))||any(candidates~=fix(candidates))|| ...
                            any(candidates<selection(1)|candidates>selection(end))|| ...
                            numel(unique(candidates))~=numel(candidates)
                        error('mdemat:geometry:PointLocationStage','Candidate cells must be distinct valid IDs in the selected range.');
                    end
                    candidates=reshape(candidates,1,[]);
                    [xi,inside]=obj.mapToReference(X(:,p),candidates,options.tolerance);
                    if ~isnumeric(xi)||~isequal(size(xi),[d,numel(candidates)])|| ...
                            any(~isfinite(xi),'all')||~islogical(inside)|| ...
                            ~isequal(size(inside),[1,numel(candidates)])
                        error('mdemat:geometry:PointLocationStage','A reference map must return finite d-by-N coordinates and a logical incidence row.');
                    end
                    candidates=candidates(inside);xi=xi(:,inside);n=numel(candidates);
                    if n==0,continue;end
                    if used+n>maxInc
                        error('mdemat:geometry:PointLocationBudget','All point-cell incidences exceed maxBytes; reduce the query batch.');
                    end
                    if used+n>capacity
                        capacity=min(maxInc,max(used+n,max(16,2*capacity)));
                        pointIds(1,capacity)=0;cellIds(1,capacity)=0;reference(:,capacity)=0;
                    end
                    ids=used+(1:n);pointIds(ids)=p;cellIds(ids)=candidates;
                    reference(:,ids)=xi;used=used+n;
                end
            end
            pointIds=pointIds(1:used);cellIds=cellIds(1:used);reference=reference(:,1:used);
            if used>0
                % The original stage/write loops already group records by
                % point. Check their within-point cell order once, after all
                % real stages, rather than dispatching per-point sorting.
                if ~isreal(cellIds) || used>1 && any(diff(pointIds)==0 & diff(cellIds)<0)
                    [~,order]=sortrows([pointIds.',cellIds.'],[1,2]);
                    pointIds=pointIds(order);cellIds=cellIds(order);reference=reference(:,order);
                end
                counts=accumarray(pointIds.',1,[np,1]).';
            else
                counts=zeros(1,np);
            end
            location=struct('PointIndices',pointIds,'Cells',cellIds,'ReferenceCoordinates',reference, ...
                'Offsets',[1,1+cumsum(counts)],'Outside',counts==0,'ReferenceConvention',obj.ReferenceConvention, ...
                'PointCount',np,'Coordinates',X,'Tolerance',options.tolerance);
        end
    end
    methods (Access=protected)
        function value=cellBatchSize(~,limit)
            value=limit;
        end
    end
    methods (Abstract, Access=protected)
        cells=candidateCells(obj,point,selection,tolerance,maxCandidates)
        [xi,inside]=mapToReference(obj,point,cells,tolerance)
    end
end
