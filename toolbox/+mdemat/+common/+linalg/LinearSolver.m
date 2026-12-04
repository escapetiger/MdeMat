classdef (Abstract) LinearSolver < handle
    %LINEARSOLVER Ax=b lifecycle; concrete methods own their actual mathematics.
    % Readonly bindings include numeric class, storage and real/complex identity.
    % Runtime callbacks cannot reenter or replace an active operator/cache.
    properties (SetAccess=private)
        NnzTh
        CondTh
        KrylovOpts
        Lhs=[]
        Rhs=[]
        Decomp=struct('type','none','data',[],'isSpd',false)
        IsPrecomputed=false
        LhsHash=[]
        RecordHash (1,1) logical
        Method (1,1) string
        Preconditioner (1,1) string
        AbsoluteTolerance (1,1) double
        LuPivotTolerance (1,2) double
        Report (1,1) struct=struct()
        Status (1,1) string="READY"
        Solution=[]
        SelectionReport (1,1) struct=struct()
    end
    properties (Access=private)
        Policy (1,1) struct
        Running (1,1) logical=false
        LhsBound (1,1) logical=false
        RhsBound (1,1) logical=false
    end
    methods
        function obj=LinearSolver(method,varargin)
            policy=mdemat.common.linalg.linearSolverPolicy(varargin{:});
            if policy.method~="auto"&&policy.method~=method,error('mdemat:linalg:MethodIdentity','Controls cannot change a concrete method.');end
            policy.method=method;obj.commitPolicy(policy);
        end
        function obj=setLhs(obj,A)
            obj.assertIdle();obj.bindLhs(A);
        end
        function obj=setRhs(obj,b)
            obj.assertIdle();obj.bindRhs(b);
        end
        function policy=settings(obj),policy=obj.Policy;end
        function obj=setOptions(obj,patch)
            obj.assertIdle();validateattributes(patch,{'struct'},{'scalar'});candidate=obj.Policy;names=fieldnames(patch);
            for k=1:numel(names)
                if ~isfield(candidate,names{k}),error('mdemat:linalg:UnknownOption','Unknown linear option.');end
                candidate.(names{k})=patch.(names{k});
            end
            candidate=mdemat.common.linalg.linearSolverPolicy(candidate);
            if candidate.method~=obj.Method,error('mdemat:linalg:MethodIdentity','Construct a different concrete solver to change method.');end
            obj.validateMethodOptions(candidate);
            if isequaln(candidate,obj.Policy),return;end
            hash=[];
            if candidate.recordHash&&isnumeric(obj.Lhs)&&~isempty(obj.Lhs),hash=mdemat.utils.base.hash(obj.Lhs);end
            obj.commitPolicy(candidate);obj.LhsHash=hash;obj.invalidate();
        end
        function obj=precompute(obj)
            obj.assertIdle();obj.Running=true;guard=onCleanup(@()obj.endRun());
            try
                obj.prepareIfNeeded();
            catch failure
                obj.Status="FAILED";obj.Report=struct('converged',false, ...
                    'Error',struct('Identifier',failure.identifier,'Message',failure.message));rethrow(failure);
            end
        end
    end
    methods (Sealed)
        function [x,stats]=solve(obj,options)
            arguments
                obj
                options.A=[]
                options.b=[]
                options.failOnFailure (1,1) logical=true
            end
            obj.assertIdle();obj.Running=true;guard=onCleanup(@()obj.endRun());
            obj.Solution=[];obj.Report=struct();obj.Status="RUNNING";
            try
                if ~isempty(options.A),obj.bindLhs(options.A);end
                if ~isempty(options.b),obj.bindRhs(options.b);end
                if ~obj.RhsBound||(~isa(obj,'mdemat.common.linalg.KrylovSolver')&&isempty(obj.Rhs))|| ...
                        (isnumeric(obj.Lhs)&&size(obj.Rhs,1)~=size(obj.Lhs,1))
                    error('mdemat:linalg:InvalidRhs','Right-hand sides must match the operator row count.');
                end
                obj.prepareIfNeeded();started=tic;
                [x,stats]=obj.solveSystem(obj.Lhs,obj.Rhs,obj.Decomp);
                if isnumeric(obj.Lhs),stats.matrixSize=size(obj.Lhs);stats.matrixNnz=nnz(obj.Lhs);
                else,stats.matrixSize=[size(obj.Rhs,1),size(obj.Rhs,1)];stats.matrixNnz=NaN;end
                stats.setupSeconds=obj.Decomp.setupSeconds;stats.solveSeconds=toc(started);
                stats.preconditionerFailure=obj.Decomp.preconditionerFailure;
                stats.selection=obj.SelectionReport;
                obj.Solution=x;obj.Report=stats;
                if stats.converged,obj.Status="CONVERGED";else,obj.Status="NOT_CONVERGED";end
                if options.failOnFailure&&~stats.converged
                    error('mdemat:linalg:ConvergenceFailed','Linear solve failed its true residual criterion (relative residual %g).',stats.relativeResidual);
                end
            catch failure
                obj.Status="FAILED";obj.Report.converged=false;
                obj.Report.Error=struct('Identifier',failure.identifier,'Message',failure.message);
                rethrow(failure);
            end
        end
    end
    methods
        function reset(obj)
            obj.assertIdle();obj.Lhs=[];obj.Rhs=[];obj.LhsBound=false;obj.RhsBound=false;obj.LhsHash=[];obj.Solution=[];obj.Report=struct();obj.Status="READY";obj.invalidate();
        end
        function value=identity(obj)
            value=obj.methodIdentity();
        end
        function candidate=cloneConfiguration(obj)
            obj.assertIdle();candidate=obj.createCopy();
            if ~strcmp(class(candidate),class(obj))||~isequaln(candidate.identity(),obj.identity())
                error('mdemat:linalg:CopyIdentity','A configuration copy must retain the exact method and parameters.');
            end
            candidate.reset();
        end
        function record=descriptor(obj)
            %DESCRIPTOR Numeric configuration only, never a live decomposition.
            record=mdemat.common.linalg.describeSolver(obj);
        end
        function bindSelection(obj,selection)
            %BINDSELECTION Factory-only descriptive record; no algorithm switch.
            obj.assertIdle();obj.SelectionReport=selection;
        end
    end
    methods (Hidden,Sealed)
        function workspace=captureWorkspace(obj)
            % Local trusted runtime snapshot, not a persistent solver record.
            % The actual owner reference deliberately prevents value-file IO.
            obj.assertIdle();obj.Running=true;guard=onCleanup(@()obj.endRun()); %#ok<NASGU>
            values=struct('Policy',obj.Policy,'Lhs',obj.Lhs,'Rhs',obj.Rhs, ...
                'LhsBound',obj.LhsBound,'RhsBound',obj.RhsBound,'Decomp',obj.Decomp, ...
                'IsPrecomputed',obj.IsPrecomputed,'LhsHash',obj.LhsHash, ...
                'Solution',obj.Solution,'Report',obj.Report,'Status',obj.Status, ...
                'SelectionReport',obj.SelectionReport);
            workspace=struct('Format','mdemat.linearRuntimeWorkspace','Version',1, ...
                'Owner',obj,'Class',class(obj),'Values',values,'Method',obj.captureMethodWorkspace());
        end
        function restoreWorkspace(obj,workspace)
            % Roll back a failed composite numerical step on this exact owner.
            obj.assertIdle();obj.Running=true;guard=onCleanup(@()obj.endRun()); %#ok<NASGU>
            expected={'Format','Version','Owner','Class','Values','Method'};
            if ~isstruct(workspace)||~isscalar(workspace)|| ...
                    ~isequal(sort(fieldnames(workspace)),sort(expected(:)))|| ...
                    ~strcmp(workspace.Format,'mdemat.linearRuntimeWorkspace')||workspace.Version~=1|| ...
                    ~isa(workspace.Owner,'mdemat.common.linalg.LinearSolver')|| ...
                    ~isscalar(workspace.Owner)||~isvalid(workspace.Owner)||workspace.Owner~=obj|| ...
                    ~strcmp(workspace.Class,class(obj))
                error('mdemat:linalg:RuntimeWorkspace','Use the locally captured workspace of this exact method instance.');
            end
            value=workspace.Values;
            names={'Policy','Lhs','Rhs','LhsBound','RhsBound','Decomp','IsPrecomputed', ...
                'LhsHash','Solution','Report','Status','SelectionReport'};
            if ~isstruct(value)||~isscalar(value)||~isequal(sort(fieldnames(value)),sort(names(:)))
                error('mdemat:linalg:RuntimeWorkspace','Incomplete numerical solver workspace.');
            end
            policy=mdemat.common.linalg.linearSolverPolicy(value.Policy);
            if policy.method~=obj.Method||~islogical(value.LhsBound)||~isscalar(value.LhsBound)|| ...
                    ~islogical(value.RhsBound)||~isscalar(value.RhsBound)|| ...
                    ~islogical(value.IsPrecomputed)||~isscalar(value.IsPrecomputed)|| ...
                    ~isstruct(value.Decomp)||~isscalar(value.Decomp)|| ...
                    ~all(isfield(value.Decomp,{'type','data','isSpd'}))|| ...
                    ~isstruct(value.Report)||~isscalar(value.Report)|| ...
                    ~isstruct(value.SelectionReport)||~isscalar(value.SelectionReport)|| ...
                    ~isstring(value.Status)||~isscalar(value.Status)|| ...
                    ~ismember(value.Status,["READY","FAILED","CONVERGED","NOT_CONVERGED"])
                error('mdemat:linalg:RuntimeWorkspace','Invalid method policy, lifecycle or cache metadata.');
            end
            if value.IsPrecomputed&&(~all(isfield(value.Decomp,{'setupSeconds','preconditionerFailure'}))|| ...
                    ~isnumeric(value.Decomp.setupSeconds)||~isscalar(value.Decomp.setupSeconds)|| ...
                    ~isreal(value.Decomp.setupSeconds)||~isfinite(value.Decomp.setupSeconds)||value.Decomp.setupSeconds<0)
                error('mdemat:linalg:RuntimeWorkspace','A prepared cache requires its complete setup metadata.');
            end
            if isnumeric(value.Lhs)
                if ~isfloat(value.Lhs)||~ismatrix(value.Lhs)||size(value.Lhs,1)~=size(value.Lhs,2)||~allfinite(value.Lhs)
                    error('mdemat:linalg:RuntimeWorkspace','A captured numeric operator must be finite and square.');
                end
            elseif ~isa(value.Lhs,'function_handle')||~isscalar(value.Lhs)
                error('mdemat:linalg:RuntimeWorkspace','Invalid captured operator action.');
            end
            if ~isfloat(value.Rhs)||~ismatrix(value.Rhs)||~allfinite(value.Rhs)|| ...
                    ~isfloat(value.Solution)||~ismatrix(value.Solution)||~allfinite(value.Solution)|| ...
                    value.LhsBound&&value.RhsBound&&isnumeric(value.Lhs)&&size(value.Rhs,1)~=size(value.Lhs,1)
                error('mdemat:linalg:RuntimeWorkspace','Invalid captured numerical fields.');
            end
            obj.validateMethodOptions(policy);
            before=obj.captureMethodWorkspace();
            try
                obj.restoreMethodWorkspace(workspace.Method);
            catch failure
                obj.restoreMethodWorkspace(before);rethrow(failure);
            end
            % All base assignments are validated before restoring derived caches.
            obj.commitPolicy(policy);obj.Lhs=value.Lhs;obj.Rhs=value.Rhs;
            obj.LhsBound=value.LhsBound;obj.RhsBound=value.RhsBound;
            obj.Decomp=value.Decomp;obj.IsPrecomputed=value.IsPrecomputed;obj.LhsHash=value.LhsHash;
            obj.Solution=value.Solution;obj.Report=value.Report;obj.Status=value.Status;
            obj.SelectionReport=value.SelectionReport;
        end
    end
    methods (Access=protected)
        function workspace=captureMethodWorkspace(~),workspace=struct();end
        function restoreMethodWorkspace(~,workspace)
            if ~isstruct(workspace)||~isscalar(workspace)||~isempty(fieldnames(workspace))
                error('mdemat:linalg:RuntimeWorkspace','A derived cache owner must implement its own runtime restore.');
            end
        end
        function value=methodIdentity(obj)
            value=struct('Class',class(obj),'Method',obj.Method,'Version',1,'Parameters',obj.Policy);
        end
        function candidate=createCopy(~) %#ok<STOUT>
            error('mdemat:linalg:CopyIdentity','This concrete method must implement createCopy.');
        end
        function validateMethodOptions(~,~)
        end
        function cache=prepareOperator(~,~)
            cache=struct('type','none','data',[],'isSpd',false,'setupSeconds',0,'preconditionerFailure','');
        end
        function cache=preparePreconditioner(obj,A)
            cache=struct('type','none','data',[],'isSpd',false,'setupSeconds',0,'preconditionerFailure','');
            if ~isnumeric(A),return;end
            cache.isSpd=ishermitian(A)&&all(real(diag(A))>0)&&all(real(diag(A))>sum(abs(A),2)-abs(diag(A)));
            strategy=obj.Preconditioner;
            if strategy=="legacy"
                strategy="none";
                if issparse(A)&&isfinite(obj.CondTh)
                    old=rng;guard=onCleanup(@()rng(old));if condest(A)>obj.CondTh,strategy="auto";end
                end
            end
            if strategy=="auto"
                strategy="none";
                if issparse(A)
                    if obj.Method=="pcg",strategy="ichol";else,strategy="ilu";end
                end
            end
            try
                if strategy=="ichol",cache.data=ichol(A,struct('type','ict','droptol',1e-4));cache.type='ichol';
                elseif strategy=="ilu",[a,b]=ilu(A,struct('type','ilutp','droptol',1e-4));cache.data=struct('L',a,'U',b);cache.type='ilu';end
            catch failure
                cache.preconditionerFailure=[failure.identifier,': ',failure.message];cache.type='none';cache.data=[];
            end
        end
        function policy=methodOptions(obj),policy=obj.Policy;end
    end
    methods (Abstract,Access=protected)
        [x,stats]=solveSystem(obj,A,b,cache)
    end
    methods (Access=private)
        function assertIdle(obj)
            if obj.Running,error('mdemat:linalg:ReentrantSolve','An active linear solve cannot be reentered or changed.');end
        end
        function endRun(obj),obj.Running=false;end
        function bindLhs(obj,A)
            if isnumeric(A)
                validateattributes(A,{'single','double'},{'square'});
                if ~allfinite(A),error('mdemat:linalg:NonfiniteSystem','System entries must be finite.');end
            elseif ~(isa(A,'function_handle')&&isscalar(A))
                error('mdemat:linalg:InvalidOperator','Supply a square floating matrix or linear action.');
            end
            same=strcmp(class(obj.Lhs),class(A))&&isequaln(obj.Lhs,A);
            if isnumeric(A),same=same&&issparse(obj.Lhs)==issparse(A)&&isreal(obj.Lhs)==isreal(A);end
            if same&&obj.LhsBound,return;end
            hash=[];if obj.RecordHash&&isnumeric(A),hash=mdemat.utils.base.hash(A);end
            obj.Lhs=A;obj.LhsBound=true;obj.LhsHash=hash;obj.invalidate();
        end
        function bindRhs(obj,b)
            if ~isfloat(b)||~ismatrix(b)||~allfinite(b),error('mdemat:linalg:NonfiniteSystem','Use finite floating RHS columns.');end
            if obj.RhsBound&&strcmp(class(b),class(obj.Rhs))&&issparse(b)==issparse(obj.Rhs)&& ...
                    isreal(b)==isreal(obj.Rhs)&&isequaln(b,obj.Rhs),return;end
            obj.Rhs=b;obj.RhsBound=true;obj.clearPublished();
        end
        function prepareIfNeeded(obj)
            if obj.IsPrecomputed,return;end
            if ~obj.LhsBound||isempty(obj.Lhs)&&~isa(obj,'mdemat.common.linalg.KrylovSolver')
                error('mdemat:common:linalg:LinearSolver:InvalidState','Set a nonempty operator first.');
            end
            started=tic;cache=obj.prepareOperator(obj.Lhs);cache.setupSeconds=toc(started);
            obj.Decomp=cache;obj.IsPrecomputed=true;
        end
        function invalidate(obj)
            obj.IsPrecomputed=false;obj.Decomp=struct('type','none','data',[],'isSpd',false);obj.clearPublished();
        end
        function clearPublished(obj)
            obj.Solution=[];obj.Report=struct();
            if ~obj.Running,obj.Status="READY";end
        end
        function commitPolicy(obj,p)
            obj.Policy=p;obj.NnzTh=p.nnzTh;obj.CondTh=p.condTh;
            obj.KrylovOpts=struct('maxIter',p.maxIter,'tol',p.tol,'restart',p.restart);
            obj.RecordHash=p.recordHash;obj.Method=p.method;obj.Preconditioner=p.preconditioner;
            obj.AbsoluteTolerance=p.absoluteTolerance;obj.LuPivotTolerance=p.luPivotTolerance;
        end
    end
end
