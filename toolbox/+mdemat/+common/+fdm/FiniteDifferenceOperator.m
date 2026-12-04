classdef (Abstract) FiniteDifferenceOperator < handle
    %FINITEDIFFERENCEOPERATOR Own a fixed Cartesian differential discretization.
    %   D=sum_k c_k tensor_j D_j^(alpha_kj), in ndgrid/column-major order.
    %   prepare publishes all stencil factors together; matrix publishes its
    %   cache only after finite/shape checks. apply never changes caller data.
    %   A specialized method can replace buildAxisStencil, applyTerm or
    %   assembleTerm. Shared weights drive both sparse and matrix-free paths.
    %   This is an FDM method family, not a cross-method Operator interface.
    properties (SetAccess=private)
        Orders
        Coefficients
        Settings
        IsPrepared = false
    end
    properties (Dependent,SetAccess=private)
        Grid
        Plan
        Shape
        NRows
    end
    properties (Access=private)
        OwnedGrid
        PreparedPlan = []
        PreparedIdentity = []
        MatrixCache = []
        Running = false
    end
    methods
        function obj=FiniteDifferenceOperator(grid,orders,coefficients,settings)
            arguments
                grid (1,1) mdemat.data.mesh.Grid
                orders (:,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative}
                coefficients (:,1) double {mustBeFinite}
                settings (1,1) struct
            end
            if isempty(orders)||size(orders,2)~=grid.NDims||numel(coefficients)~=size(orders,1)
                error('mdemat:fdm:DerivativeOrder','Supply one multi-index and coefficient per differential term.');
            end
            obj.OwnedGrid=copyGrid(grid);obj.Orders=orders;obj.Coefficients=coefficients;
            obj.Settings=settings;
        end
        function value=get.Grid(obj),value=copyGrid(obj.OwnedGrid);end
        function value=get.Plan(obj)
            obj.prepare();value=obj.PreparedPlan;value.Grid=copyGrid(obj.OwnedGrid);
        end
        function value=get.Shape(obj)
            [~,value]=fdmLayout(obj.OwnedGrid,obj.Settings.location,obj.Settings.periodic,obj.Settings.maxBytes);
        end
        function value=get.NRows(obj),value=prod(obj.Shape);end
        function identity=algorithmIdentity(obj)
            identity=struct('Class',class(obj),'Version',1,'Orders',obj.Orders, ...
                'Coefficients',obj.Coefficients,'Parameters',obj.algorithmParameters());
        end
    end
    methods (Sealed)
        function prepare(obj)
            obj.beginOperation();guard=onCleanup(@()obj.endOperation()); %#ok<NASGU>
            identity=obj.algorithmIdentity();
            if obj.IsPrepared&&isequaln(obj.PreparedIdentity,identity),return;end
            candidate=obj.preparePlan(obj.OwnedGrid,obj.Orders,obj.Settings);
            [~,shape,count]=fdmValidatePlan(candidate);
            [~,expectedShape,expectedCount,location,periodic]=fdmLayout(obj.OwnedGrid, ...
                obj.Settings.location,obj.Settings.periodic,obj.Settings.maxBytes);
            if ~isequal(candidate.Orders,obj.Orders)||~isequal(shape,expectedShape)||count~=expectedCount|| ...
                    ~isequal(candidate.Location,location)||~isequal(candidate.Periodic,periodic)|| ...
                    ~isequal(mdemat.data.mesh.describeRepresentation(candidate.Grid), ...
                        mdemat.data.mesh.describeRepresentation(obj.OwnedGrid))
                error('mdemat:fdm:InvalidPlan','A method stage changed the declared differential layout.');
            end
            % Validate complete row storage before publishing a prepared plan.
            for j=1:numel(shape)
                for m=unique(obj.Orders(:,j)).'
                    if m>0,fdmStencilEntries(candidate.AxisStencils{j}{m},obj.Settings.maxBytes);end
                end
            end
            if ~isequaln(identity,obj.algorithmIdentity())
                error('mdemat:fdm:ConfigurationChanged','Numerical configuration changed during preparation.');
            end
            obj.PreparedPlan=candidate;obj.PreparedIdentity=identity;
            obj.MatrixCache=[];obj.IsPrepared=true;
        end
        function values=apply(obj,field,options)
            arguments
                obj
                field (:,:) double {mustBeFinite}
                options.operation (1,1) string {mustBeMember(options.operation,["normal","transpose","adjoint"])} = "normal"
            end
            obj.prepare();obj.beginOperation();guard=onCleanup(@()obj.endOperation()); %#ok<NASGU>
            if size(field,1)~=obj.NRows,error('mdemat:fdm:Shape','Field needs one row per Cartesian sample.');end
            fdmBudget(48*numel(field),obj.Settings.maxBytes);
            values=zeros(size(field),'like',field);
            for k=1:size(obj.Orders,1)
                term=obj.applyTerm(obj.PreparedPlan,field,k,options.operation);
                obj.validateAction(term,size(field));c=obj.checkedCoefficient(k);
                if options.operation=="adjoint",c=conj(c);end
                values=values+c*term;
            end
            obj.validateAction(values,size(field));obj.requirePreparedIdentity();
        end
        function matrix=matrix(obj)
            obj.prepare();obj.beginOperation();guard=onCleanup(@()obj.endOperation()); %#ok<NASGU>
            if ~isempty(obj.MatrixCache),matrix=obj.MatrixCache;return;end
            n=obj.NRows;fdmBudget(16*(n+1),obj.Settings.maxBytes);candidate=sparse(n,n);
            for k=1:size(obj.Orders,1)
                term=obj.assembleTerm(obj.PreparedPlan,k);
                obj.validateAction(term,[n,n]);
                fdmBudget(48*(nnz(candidate)+nnz(term))+16*(n+1),obj.Settings.maxBytes);
                candidate=candidate+obj.checkedCoefficient(k)*term;
            end
            obj.validateAction(candidate,[n,n]);obj.requirePreparedIdentity();
            obj.MatrixCache=candidate;matrix=candidate;
        end
        function lift=boundaryLift(obj,boundaryData)
            % Each cell supplies the affine ghost data for its differential term.
            obj.prepare();obj.beginOperation();guard=onCleanup(@()obj.endOperation()); %#ok<NASGU>
            if ~iscell(boundaryData)||numel(boundaryData)~=size(obj.Orders,1)
                error('mdemat:fdm:BoundaryLift','Supply one boundary-data entry per differential term.');
            end
            lift=[];
            for k=1:numel(boundaryData)
                if isempty(boundaryData{k}),continue;end
                term=obj.liftTerm(obj.PreparedPlan,boundaryData{k},k);
                if isempty(lift),lift=zeros(size(term),'like',term);end
                obj.validateAction(term,size(lift));lift=lift+obj.checkedCoefficient(k)*term;
            end
            if isempty(lift),lift=zeros(obj.NRows,1);end
            obj.validateAction(lift,[obj.NRows,size(lift,2)]);obj.requirePreparedIdentity();
        end
        function reset(obj)
            obj.beginOperation();guard=onCleanup(@()obj.endOperation()); %#ok<NASGU>
            obj.PreparedPlan=[];obj.PreparedIdentity=[];obj.MatrixCache=[];obj.IsPrepared=false;
        end
    end
    methods (Access=protected)
        function plan=preparePlan(obj,grid,orders,settings)
            plan=fdmPreparePlan(grid,orders,settings,@(nodes,m,opts)obj.buildAxisStencil(nodes,m,opts));
        end
        function stencil=buildAxisStencil(~,nodes,order,settings)
            args=namedargs2cell(settings);stencil=mdemat.common.fdm.axisStencil(nodes,order,args{:});
        end
        function values=applyTerm(obj,plan,field,term,operation)
            values=mdemat.common.fdm.applyDerivative(plan,field,term=term,operation=operation,maxBytes=obj.Settings.maxBytes);
        end
        function matrix=assembleTerm(obj,plan,term)
            matrix=mdemat.common.fdm.derivativeMatrix(plan,term=term,maxBytes=obj.Settings.maxBytes);
        end
        function values=liftTerm(obj,plan,data,term)
            values=mdemat.common.fdm.boundaryLift(plan,data,term=term,maxBytes=obj.Settings.maxBytes);
        end
        function parameters=algorithmParameters(~),parameters=struct();end
        function coefficient=termCoefficient(obj,term),coefficient=obj.Coefficients(term);end
    end
    methods (Access=private)
        function beginOperation(obj)
            if obj.Running,error('mdemat:fdm:Busy','A finite-difference operation cannot be reentered or reset by its stages.');end
            obj.Running=true;
        end
        function endOperation(obj),obj.Running=false;end
        function coefficient=checkedCoefficient(obj,term)
            coefficient=obj.termCoefficient(term);
            if ~isa(coefficient,'double')||~isscalar(coefficient)||~isfinite(coefficient)
                error('mdemat:fdm:Candidate','Each differential term has one finite double coefficient.');
            end
        end
        function requirePreparedIdentity(obj)
            if ~isequaln(obj.PreparedIdentity,obj.algorithmIdentity())
                error('mdemat:fdm:ConfigurationChanged','Numerical configuration changed during an operator action.');
            end
        end
        function validateAction(~,value,shape)
            if ~isa(value,'double')||~isequal(size(value),shape)||~allfinite(value)
                error('mdemat:fdm:Candidate','A differential stage must return a finite double array of the declared shape.');
            end
        end
    end
end
function grid=copyGrid(source)
% Coordinates are immutable snapshots; no cell/coordinate tensor is materialized.
if source.IsUniform,grid=mdemat.data.mesh.Grid.uniform(source.BBox,source.Resolution);
else,grid=mdemat.data.mesh.Grid(source.Vertices);end
end
