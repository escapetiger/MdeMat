classdef (Abstract) FiniteDifferenceSolver < handle
    %FINITEDIFFERENCESOLVER Nodal difference PDE state/cache ownership.
    % Grid uses tensor differences; Triangulation uses polynomial-exact
    % generalized differences at its vertices. Neither path switches to FEM.
    % Concrete elliptic and evolution methods retain their mathematical APIs.
    % Constructors defer overridable preparation until the complete child exists.
    properties (SetAccess=private)
        Grid
        SpatialOperator = []
        Solution = struct()
        Report = struct()
        Status = "UNPREPARED"
    end
    properties (Access=private)
        ProvidedOperator = []
        PreparedSettings = []
        PreparedIdentity = []
        Running = false
    end
    methods
        function obj=FiniteDifferenceSolver(grid,options)
            arguments
                grid (1,1) {mustBeA(grid,{'mdemat.data.mesh.Grid','mdemat.data.mesh.Triangulation'})}
                options.operator = []
            end
            if ~isempty(options.operator)&&(~isscalar(options.operator)|| ...
                    ~(isa(options.operator,'mdemat.common.fdm.LaplacianOperator')|| ...
                    isa(options.operator,'mdemat.common.fdm.GeneralizedLaplacianOperator')))
                error('mdemat:fdm:SpatialMethod','Supply an actual Cartesian or generalized Laplacian method.');
            end
            if isa(grid,'mdemat.data.mesh.Grid')
                if grid.IsUniform,obj.Grid=mdemat.data.mesh.Grid.uniform(grid.BBox,grid.Resolution);
                else,obj.Grid=mdemat.data.mesh.Grid(grid.Vertices);end
            else
                obj.Grid=mdemat.data.mesh.restoreRepresentation(mdemat.data.mesh.describeRepresentation(grid));
            end
            obj.ProvidedOperator=options.operator;
        end
    end
    methods (Sealed)
        function reset(obj)
            obj.assertIdle();obj.resetMethodState();
            obj.SpatialOperator=[];obj.PreparedSettings=[];obj.PreparedIdentity=[];
            obj.Solution=struct();obj.Report=struct();obj.Status="UNPREPARED";
        end
    end
    methods (Sealed,Access=protected)
        function beginSolve(obj)
            obj.assertIdle();obj.Running=true;
            try
                obj.resetMethodState();
                obj.Solution=struct();obj.Report=struct();obj.Status="RUNNING";
            catch failure
                obj.Running=false;rethrow(failure);
            end
        end
        function endSolve(obj),obj.Running=false;end
        function failSolve(obj,failure)
            if mdemat.common.execution.isStopped(failure)
                obj.Status="PARTIAL";control=mdemat.common.execution.currentControl();
                if ~isempty(control)&&~isempty(fieldnames(control.Snapshot))
                    obj.Solution=control.Snapshot.Value;obj.Report=control.Snapshot.Report;
                end
                return
            end
            obj.Status="FAILED";obj.Solution=struct();
            obj.Report=struct('Status','FAILED','Converged',false, ...
                'ErrorIdentifier',failure.identifier,'ErrorMessage',failure.message);
        end
        function [solution,report]=publish(obj,solution,report)
            if ~isstruct(solution)||~isfield(solution,'Values')|| ...
                    ~isa(solution.Values,'double')||size(solution.Values,1)~=obj.SpatialOperator.NRows|| ...
                    ~allfinite(solution.Values)||~isstruct(report)||~isscalar(report)|| ...
                    ~isfield(report,'Converged')||~isscalar(report.Converged)
                error('mdemat:fdm:Candidate','A PDE result must contain finite full-grid fields and explicit convergence.');
            end
            if ~isequaln(obj.PreparedIdentity,obj.SpatialOperator.algorithmIdentity())
                error('mdemat:fdm:ConfigurationChanged','The spatial method changed during the PDE solve; the result cannot be committed.');
            end
            report.SpatialMethod=obj.PreparedIdentity;report.Solver=class(obj);
            if isa(obj.SpatialOperator,'mdemat.common.fdm.GeneralizedLaplacianOperator')
                plan=obj.SpatialOperator.Plan;
                solution.Coordinates=plan.Points;solution.VertexToNode=plan.MeshVertexToNode;
            end
            obj.Solution=solution;obj.Report=report;
            obj.Status="NOT_CONVERGED";
            if report.Converged
                obj.Status="COMPLETED";
            elseif isfield(report,'Execution')&&strcmp(report.Execution.Status,'PARTIAL')
                obj.Status="PARTIAL";
            end
            time=[];if isfield(solution,'Time'),time=solution.Time;end
            mdemat.common.execution.acceptBoundary(struct('Kind','solved','Time',time, ...
                'Status',char(obj.Status),'Algorithm',class(obj)),solution,report);
        end
        function operator=prepareSpatial(obj,options)
            settings=struct('location',"node",'periodic',false,'widths',3, ...
                'boundaryWidths',[],'axisClosures',{{}},'polynomialDegree',2, ...
                'neighborCount',[],'maxBytes',256*1024^2);
            for name=fieldnames(settings).'
                if isfield(options,name{1}),settings.(name{1})=options.(name{1});end
            end
            if isa(obj.Grid,'mdemat.data.mesh.Grid')
                if settings.polynomialDegree~=2||~isempty(settings.neighborCount)
                    error('mdemat:fdm:CartesianStencil','Cartesian stencils use widths; polynomialDegree/neighborCount configure generalized differences.');
                end
                % Existing concrete overrides receive their actual Cartesian
                % stage vocabulary, without unrelated generalized controls.
                settings=rmfield(settings,{'polynomialDegree','neighborCount'});
            end
            key=canonical(settings,obj.Grid.NDims);
            if ~isempty(obj.SpatialOperator)&&isequaln(key,obj.PreparedSettings)&& ...
                    isequaln(obj.PreparedIdentity,obj.SpatialOperator.algorithmIdentity())
                operator=obj.SpatialOperator;return
            end
            candidate=obj.ProvidedOperator;
            if isempty(candidate),candidate=obj.createSpatialOperator(settings);end
            compatible=isa(obj.Grid,'mdemat.data.mesh.Grid')&&isa(candidate,'mdemat.common.fdm.LaplacianOperator')|| ...
                isa(obj.Grid,'mdemat.data.mesh.Triangulation')&&isa(candidate,'mdemat.common.fdm.GeneralizedLaplacianOperator');
            if ~isscalar(candidate)||~compatible|| ...
                    ~isequaln(canonical(candidate.Settings,obj.Grid.NDims),key)|| ...
                    ~isequal(mdemat.data.mesh.describeRepresentation(candidate.Grid),mdemat.data.mesh.describeRepresentation(obj.Grid))
                error('mdemat:fdm:SpatialMethod','The actual method must match Grid, sampling, closures and budget.');
            end
            candidate.prepare();identity=candidate.algorithmIdentity();
            obj.SpatialOperator=candidate;obj.PreparedSettings=key;obj.PreparedIdentity=identity;
            operator=candidate;
        end
    end
    methods (Access=protected)
        function resetMethodState(~)
        end
        function operator=createSpatialOperator(obj,settings)
            if isa(obj.Grid,'mdemat.data.mesh.Triangulation')
                args=namedargs2cell(settings);operator=mdemat.common.fdm.GeneralizedLaplacianOperator(obj.Grid,args{:});
            else
                args=namedargs2cell(settings);operator=mdemat.common.fdm.LaplacianOperator(obj.Grid,args{:});
            end
        end
        function matrix=assembleDifferentialOperator(~,operator,kappa)
            matrix=-kappa*operator.matrix();
        end
        function constraints=assembleBoundary(~,plan,boundaries,masks,maxBytes)
            constraints=mdemat.common.fdm.boundaryRows(plan,boundaries,faceMasks=masks,maxBytes=maxBytes);
        end
        function [matrix,right,recovery]=reduceBoundary(~,matrix,right,constraints,varargin)
            [matrix,right,recovery]=mdemat.common.fdm.applyBoundary(matrix,right,constraints,varargin{:});
        end
        function values=recoverFields(~,reduced,recovery,constraints,fieldCount)
            values=zeros(recovery.Size,fieldCount);values(recovery.FreeIndices,:)=reduced;
            if ~isempty(recovery.FixedIndices),values(recovery.FixedIndices,:)=constraints.FixedValues;end
        end
    end
    methods (Access=private)
        function assertIdle(obj)
            if obj.Running,error('mdemat:fdm:Busy','An active finite-difference PDE solve cannot be reentered or reset.');end
        end
    end
end
function value=canonical(value,d)
if ~isfield(value,'polynomialDegree'),value.polynomialDegree=2;end
if ~isfield(value,'neighborCount'),value.neighborCount=[];end
if isempty(value.neighborCount),value.neighborCount=[];end
for name={'location','periodic','widths'}
    if isscalar(value.(name{1})),value.(name{1})=repmat(value.(name{1}),1,d);end
    value.(name{1})=reshape(value.(name{1}),1,[]);
end
if isempty(value.boundaryWidths),value.boundaryWidths=value.widths;
elseif isscalar(value.boundaryWidths),value.boundaryWidths=repmat(value.boundaryWidths,1,d);end
value.boundaryWidths=reshape(value.boundaryWidths,1,[]);
if isempty(value.axisClosures),value.axisClosures=cell(1,d);end
end
