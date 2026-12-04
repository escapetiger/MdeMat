classdef BarycentricInterpolator < handle
    %BARYCENTRICINTERPOLATOR Polynomial interpolation on immutable real nodes.
    %   P=BarycentricInterpolator(X) owns w_i proportional to
    %   1/prod(X_i-X_j,j~=i). evaluate(Y,Q) evaluates the unique polynomial
    %   through node-by-field Y; all trailing field axes are preserved.
    %   Computation uses double precision, including single input conversion.
    %   prepare(Q) retains a fixed-query map for repeated evaluate(Y) calls.
    %   Node conditioning/Runge effects remain properties of the polynomial.
    properties (SetAccess=private)
        Nodes
        Weights
        Queries = []
        IsPrepared (1,1) logical = false
        MaxWorkBytes (1,1) double
        MaxMatrixBytes (1,1) double
    end
    properties (Access=private)
        QueryMatrix = []
        PreparedParameters = struct()
        Running (1,1) logical = false
    end
    methods
        function obj=BarycentricInterpolator(nodes,options)
            arguments
                nodes
                options.maxWorkBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 64*1024^2
                options.maxMatrixBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 256*1024^2
            end
            if ~isfloat(nodes)||~isreal(nodes)||~isvector(nodes)||isempty(nodes)||any(~isfinite(nodes),'all')
                error('mdemat:interpolate:Nodes','Nodes must be a nonempty finite real floating-point vector.');
            end
            obj.Nodes=double(nodes(:));
            obj.Weights=mdemat.common.interpolate.barycentricWeights(obj.Nodes);
            obj.MaxWorkBytes=options.maxWorkBytes;
            obj.MaxMatrixBytes=options.maxMatrixBytes;
        end

        function prepare(obj,queries)
            %PREPARE Atomically replace the retained fixed-query map.
            guard=obj.beginOperation();parameters=obj.checkedParameters(); %#ok<NASGU>
            candidate=obj.buildMatrix(queries);obj.validateRows(candidate,numel(queries));
            obj.requireParameters(parameters);
            obj.Queries=double(queries(:));
            obj.QueryMatrix=candidate;
            obj.PreparedParameters=parameters;obj.IsPrepared=true;
        end

        function values=evaluate(obj,samples,queries)
            %EVALUATE Direct and prepared maps share interpolationRows.
            guard=obj.beginOperation();parameters=obj.checkedParameters(); %#ok<NASGU>
            if ~isfloat(samples)||size(samples,1)~=numel(obj.Nodes)||any(~isfinite(samples),'all')
                error('mdemat:interpolate:Samples','Use finite floating samples with one first-axis row per node.');
            end
            shape=size(samples);samples=reshape(double(samples),numel(obj.Nodes),[]);
            if nargin>=3
                [~,~,queries]=validateBarycentric(obj.Nodes,obj.Weights,queries);
                count=numel(queries);values=zeros(count,size(samples,2),'like',samples);
                block=floor(obj.MaxWorkBytes/(6*numel(obj.Nodes)*8));
                if count>0&&block<1,error('mdemat:interpolate:MemoryBudget','maxWorkBytes cannot hold one interpolation row.');end
                for first=1:max(1,block):count
                    rows=first:min(count,first+block-1);
                    map=obj.interpolationRows(queries(rows));obj.validateRows(map,numel(rows));
                    values(rows,:)=map*samples;
                end
            else
                if ~obj.IsPrepared,error('mdemat:interpolate:Unprepared','Call prepare(queries) or supply explicit queries.');end
                if ~isequaln(parameters,obj.PreparedParameters)
                    error('mdemat:interpolate:StaleMap','Mathematical parameters changed; clearMap and prepare the queries again.');
                end
                count=numel(obj.Queries);values=obj.QueryMatrix*samples;
            end
            obj.requireParameters(parameters);
            if any(~isfinite(values),'all'),error('mdemat:interpolate:ValueRange','Interpolated values exceed the output precision range.');end
            values=reshape(values,[count,shape(2:end)]);
        end

        function value=matrix(obj,queries)
            %MATRIX Build the actual interpolation map without retaining it.
            guard=obj.beginOperation();parameters=obj.checkedParameters(); %#ok<NASGU>
            value=obj.buildMatrix(queries);obj.requireParameters(parameters);
        end

        function clearMap(obj)
            %CLEARMAP Release derived query storage; keep immutable nodes.
            obj.assertIdle();
            obj.QueryMatrix=[];obj.Queries=[];obj.IsPrepared=false;obj.PreparedParameters=struct();
        end
    end
    methods (Access=protected)
        function parameters=mapParameters(~)
            % A variant declares only mathematical knobs, excluding counters.
            % Parameter changes invalidate prepared maps; no property reflection.
            parameters=struct();
        end
        function rows=interpolationRows(obj,queries)
            % One mathematical row definition for every public path.
            rows=barycentricRows(obj.Nodes,obj.Weights,queries(:));
        end
    end
    methods (Access=private)
        function value=buildMatrix(obj,queries)
            [~,~,queries]=validateBarycentric(obj.Nodes,obj.Weights,queries);
            nodes=numel(obj.Nodes);count=numel(queries);
            retained=8*nodes*count;block=floor((obj.MaxMatrixBytes-retained)/(6*nodes*8));
            if retained>obj.MaxMatrixBytes||count>0&&block<1
                error('mdemat:interpolate:MemoryBudget','maxMatrixBytes cannot hold the matrix and one working row.');
            end
            value=zeros(count,nodes);
            for first=1:max(1,block):count
                rows=first:min(count,first+block-1);
                candidate=obj.interpolationRows(queries(rows));obj.validateRows(candidate,numel(rows));
                value(rows,:)=candidate;
            end
        end
        function guard=beginOperation(obj)
            obj.assertIdle();obj.Running=true;guard=onCleanup(@()obj.endOperation());
        end
        function assertIdle(obj)
            if obj.Running,error('mdemat:interpolate:Busy','An interpolation operation cannot reenter or clear its prepared map.');end
        end
        function endOperation(obj),obj.Running=false;end
        function parameters=checkedParameters(obj)
            parameters=obj.mapParameters();
            if ~plainParameters(parameters)
                error('mdemat:interpolate:MapParameters','Map parameters must contain ordinary value data.');
            end
        end
        function requireParameters(obj,parameters)
            if ~isequaln(parameters,obj.checkedParameters())
                error('mdemat:interpolate:MapChanged','Mathematical parameters changed during interpolation.');
            end
        end
        function validateRows(obj,rows,count)
            if ~isfloat(rows)||~isequal(size(rows),[count,numel(obj.Nodes)])||any(~isfinite(rows),'all')
                error('mdemat:interpolate:Rows','Interpolation rows require finite queries-by-nodes values.');
            end
        end
    end
end

function yes=plainParameters(value)
if isnumeric(value)||islogical(value)||ischar(value)||isstring(value),yes=true;
elseif iscell(value),yes=all(cellfun(@plainParameters,value),'all');
elseif isstruct(value),yes=all(cellfun(@plainParameters,struct2cell(value)),'all');
else,yes=false;end
end
