classdef (Abstract) DaeIntegrator < handle
    %DAEINTEGRATOR Own a residual trajectory R(t,y,yprime)=0.
    %   initialize requires an explicit consistent state/derivative pair.
    %   Use consistentInitial to construct one under chosen fixed masks.
    %   The object retains accepted BDF history and derivative, not observers.
    %   Supported residual methods are BDF and stiffly accurate positive-
    %   diagonal DIRK. This is not a general high-index DAE certificate.
    properties (Dependent, SetAccess=private)
        Derivative
    end
    properties (SetAccess=private)
        Method
        Time = []
        State = []
        AcceptedSteps = 0
        Status = "UNINITIALIZED"
        Report = struct()
    end
    properties (Access=private)
        Tableau
        Problem = struct()
        Memory = []
        InitialTime = []
        ModelIdentity = struct()
        Initialized = false
        Running = false
    end
    properties (Access=protected)
        Definition
        AlgorithmVersion = 1
    end
    methods
        function obj=DaeIntegrator(definition)
            arguments
                definition (1,1) struct
            end
            obj.Definition=definition;obj.Method=definition.Name;obj.Tableau=struct();
            if definition.Name=="dirk",obj.Tableau=rmfield(definition,{'Name','Family','Steps'});end
            obj.validateMethod();
        end

        function [candidate,work,info]=applySubflow(obj,problem,state,time,h,work)
            %APPLYSUBFLOW Residual formula only; no accepted clock is committed.
            if nargin<6,work=[];end
            obj.requireIdle();obj.Running=true;guard=onCleanup(@()obj.endRun());
            problem=obj.bindProblem(problem);
            [candidate,work,info]=obj.step(problem,state,time,h,work);
            obj.validateCandidate(candidate,state);
            obj.validateStepInfo(info);
            work=obj.promoteMemory(work,candidate,state);clear guard
        end
        function value=configuration(obj)
            value=struct('Method',obj.Definition,'Algorithm',obj.methodIdentity());
        end
        function identity=methodIdentity(obj)
            identity=struct('Class',class(obj),'Version',obj.AlgorithmVersion,'Parameters',obj.algorithmParameters());
        end

        function initialize(obj,problem,initial,initialDerivative,time,options)
            arguments
                obj
                problem (1,1) struct
                initial {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
                initialDerivative {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
                time (1,1) double {mustBeReal,mustBeFinite}
                options.modelIdentity (1,1) struct = struct()
            end
            obj.requireIdle();obj.Running=true;guard=onCleanup(@()obj.endRun());
            try
                problem=obj.bindProblem(problem);
                obj.validateInitial(problem,initial,initialDerivative,time);
                problem.InitialDerivative=initialDerivative;
                obj.adopt(problem,initial,time,[],0,time,options.modelIdentity);
            catch failure
                obj.recordFailure(failure);rethrow(failure);
            end
            clear guard;
        end

        function [value,info]=advance(obj,target)
            arguments
                obj
                target (1,1) double {mustBeReal,mustBeFinite}
            end
            obj.requireIdle();obj.Running=true;guard=onCleanup(@()obj.endRun());
            [value,info]=obj.advanceAccepted(target);
            clear guard;
        end

        function [final,report,continuation]=solve(obj,problem,initial,initialDerivative,interval,options)
            arguments
                obj
                problem (1,1) struct
                initial {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
                initialDerivative {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
                interval (1,2) double {mustBeReal,mustBeFinite}
                options.dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
                options.method (1,1) string = ""
                options.continuation (1,1) struct = struct()
                options.maxAcceptedSteps (1,1) double = Inf
                options.observer = []
                options.sample = []
                options.assess = []
                options.stop = []
                options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
                options.checkpoint = []
                options.modelIdentity (1,1) struct = struct()
                options.history (1,1) logical = false
                options.maxHistory (1,1) double = Inf
                options.onFailure (1,1) string = "throw"
                options.onOutputFailure (1,1) string = "throw"
            end
            obj.requireIdle();obj.Running=true;guard=onCleanup(@()obj.endRun());
            try
                problem=obj.bindProblem(problem);
                if ~plainIdentity(options.modelIdentity)
                    error('mdemat:dae:InvalidIdentity','Model identity must be ordinary numeric/text data, without resources or code.');
                end
                options.continuation=obj.importContinuation(options.continuation);
                obj.validateResume(options.continuation,interval);
                if strlength(options.method)>0 && ~obj.matchesMethodLabel(options.method,obj.Tableau)
                    error('mdemat:dae:MethodMismatch','The solve method must match the constructed integrator.');
                end
                if ~isequal(size(initial),size(initialDerivative))
                    error('mdemat:dae:InvalidInitialData','Initial state and derivative axes must agree.');
                end
                if isempty(fieldnames(options.continuation))
                    obj.validateInitial(problem,initial,initialDerivative,interval(1));
                end
                problem.InitialDerivative=initialDerivative;
                identity=struct('ProblemForm',"residual-dae",'Method',obj.Definition,'Algorithm',obj.methodIdentity());
                if isfield(problem,'Startup'),identity.Startup=problem.Startup;end
                index=0;
                if ~isempty(fieldnames(options.continuation)) && isfield(options.continuation,'AcceptedIndex')
                    index=options.continuation.AcceptedIndex;
                end
                adopted=false;
                stepper=struct('Prepare',@prepare,'Advance',@advanceOwned, ...
                    'DelegatedClock',@(~)obj.Time,'Capture',@captureRun);
                [final,report,continuation]=mdemat.common.execution.evolve(problem,initial,interval,stepper, ...
                    stepSize=options.dt,continuation=options.continuation,maxAcceptedSteps=options.maxAcceptedSteps, ...
                    observer=options.observer,sample=options.sample,assess=options.assess,stop=options.stop, ...
                    runtime=options.runtime,checkpoint=options.checkpoint,modelIdentity=options.modelIdentity,methodIdentity=identity, ...
                    history=options.history,maxHistory=options.maxHistory,onFailure=options.onFailure,onOutputFailure=options.onOutputFailure);
                if ~adopted
                    if isfield(report,'Error')&&isfield(report.Error,'Identifier')&&~isempty(report.Error.Identifier)
                        error(report.Error.Identifier,'%s',report.Error.Message);
                    end
                    error('mdemat:dae:PreparationFailed','The integrator did not adopt a new accepted state.');
                end
            catch failure
                obj.recordFailure(failure);rethrow(failure);
            end
            obj.Status=string(report.Status);obj.Report=report;
            clear guard;
            function work=prepare(p,u,t,memory)
                obj.validateMemory(memory,u,t);
                obj.validateProgress(memory,index,t,interval(1));
                obj.adopt(p,u,t,memory,index,interval(1),options.modelIdentity);adopted=true;work=[];
            end
            function memory=captureRun(~)
                if ~adopted,error('mdemat:dae:PreparationFailed','No new accepted method memory exists.');end
                memory=obj.captureMemory();
            end
            function [u,work,info]=advanceOwned(~,accepted,ends,~)
                if obj.Time~=ends(1)||~isequaln(obj.State,accepted)
                    error('mdemat:dae:AcceptedStateMismatch','Driver and owned accepted state differ.');
                end
                [u,info]=obj.advanceAccepted(ends(2));work=[];
            end
        end

        function value=get.Derivative(obj)
            if ~obj.Initialized,value=[];elseif isempty(obj.Memory),value=obj.Problem.InitialDerivative;
            else,value=obj.Memory.Derivative;end
        end

        function record=snapshot(obj)
            if ~obj.Initialized,error('mdemat:dae:NotInitialized','No accepted state is available.');end
            record=struct('Format','mdemat.daeIntegrator','Version',2,'Method',obj.Definition,'Algorithm',obj.methodIdentity(), ...
                'Time',obj.Time,'InitialTime',obj.InitialTime,'InitialDerivative',obj.Problem.InitialDerivative,'State',obj.State, ...
                'MethodState',obj.captureMemory(),'AcceptedSteps',obj.AcceptedSteps,'ModelIdentity',obj.ModelIdentity);
        end

        function restore(obj,problem,record,options)
            arguments
                obj
                problem (1,1) struct
                record (1,1) struct
                options.modelIdentity (1,1) struct = struct()
            end
            obj.requireIdle();obj.Running=true;guard=onCleanup(@()obj.endRun());
            try
                problem=obj.bindProblem(problem);
                record=obj.importSnapshot(record);
                required={'Format','Version','Method','Algorithm','Time','InitialTime','InitialDerivative','State','MethodState','AcceptedSteps','ModelIdentity'};
                valid=isequal(sort(fieldnames(record)),sort(required(:)))&& ...
                    isequal(record.Format,'mdemat.daeIntegrator')&&isequal(record.Version,2)&&isequaln(record.Algorithm,obj.methodIdentity())&& ...
                    isequaln(record.Method,obj.Definition)&&isequaln(record.ModelIdentity,options.modelIdentity);
                if ~valid,error('mdemat:dae:InvalidSnapshot','Snapshot method, model or schema differs.');end
                validateattributes(record.State,{'single','double'},{'finite','nonempty'});
                validateattributes(record.Time,{'double'},{'real','finite','scalar'});
                validateattributes(record.InitialTime,{'double'},{'real','finite','scalar','<=',record.Time});
                validateattributes(record.AcceptedSteps,{'double'},{'real','finite','scalar','integer','nonnegative'});
                validateattributes(record.InitialDerivative,{'single','double'},{'finite','size',size(record.State)});
                problem.InitialDerivative=record.InitialDerivative;
                if isempty(record.MethodState),obj.validateInitial(problem,record.State,record.InitialDerivative,record.Time);end
                obj.validateMemory(record.MethodState,record.State,record.Time);
                obj.validateProgress(record.MethodState,record.AcceptedSteps,record.Time,record.InitialTime);
                obj.adopt(problem,record.State,record.Time,record.MethodState,record.AcceptedSteps,record.InitialTime,options.modelIdentity);
            catch failure
                obj.recordFailure(failure);rethrow(failure);
            end
            clear guard;
        end

        function reset(obj)
            obj.requireIdle();obj.Problem=struct();obj.Memory=[];obj.State=[];obj.Time=[];
            obj.InitialTime=[];obj.AcceptedSteps=0;obj.ModelIdentity=struct();
            obj.Initialized=false;obj.Status="UNINITIALIZED";obj.Report=struct();
        end
    end
    methods (Abstract,Access=protected)
        [candidate,work,info]=step(obj,problem,state,time,h,work)
    end
    methods (Access=protected)
        function parameters=algorithmParameters(~)
            parameters=struct();
        end
        function [u,work]=prepareStep(obj,problem,state,t,h,work)
            validateattributes(state,{'single','double'},{'finite','nonempty'});
            validateattributes(t,{'double'},{'real','finite','scalar'});
            validateattributes(h,{'double'},{'real','finite','positive','scalar'});
            if ~isfinite(t+h),error('mdemat:dae:InvalidProblem','Finite formula endpoint required.');end
            u=state(:);
            if isempty(work)
                derivative=zeros(size(state),'like',state);
                if isfield(problem,'InitialDerivative'),derivative=problem.InitialDerivative;end
                work=struct('Type',"mdemat.residualDaeMethod",'Version',1,'Method',obj.Definition, ...
                    'Shape',size(state),'History',{{}},'Times',zeros(1,0),'Derivative',derivative);
            elseif ~isstruct(work)||~isscalar(work)||~isfield(work,'Type')|| ...
                    work.Type~="mdemat.residualDaeMethod"||~isequaln(work.Method,obj.Definition)||~isequal(work.Shape,size(state))
                error('mdemat:dae:InvalidContinuation','Residual method and coefficient axes must match.');
            end
        end
        function [candidate,work,info]=completeStep(obj,result,derivative,accepted,t,work,reports)
            obj.validateCandidate(result,accepted,false);candidate=reshape(result,size(accepted));
            work.Derivative=reshape(derivative,size(accepted));
            work.History=[{accepted},work.History];work.History=work.History(1:min(obj.Definition.Steps-1,numel(work.History)));
            work.Times=[t,work.Times];work.Times=work.Times(1:min(obj.Definition.Steps,numel(work.Times)));
            info=struct('Accepted',true,'InnerReport',struct('Method',obj.Method,'StageReports',{reports},'Derivative',work.Derivative));
        end
        function [Y,report]=solveStage(obj,problem,t,a,base,guess,shape)
            residual=@(v)obj.stageResidual(problem,t,v,(v-base)/a,shape);
            tolerance=1e-11;if isfield(problem,'Tolerance'),tolerance=problem.Tolerance;end
            limit=30;if isfield(problem,'MaxIterations'),limit=problem.MaxIterations;end
            scale=residualScale(problem,numel(guess));
            options=struct('fTol',tolerance,'residualScale',scale,'xTol',eps(class(guess)), ...
                'maxIter',limit,'differenceScheme','central4');
            if isfield(problem,'Jacobian')&&~isempty(problem.Jacobian)
                options.jacFun=@(y)obj.stageJacobian(problem,t,y,(y-base)/a,a,shape);
            end
            initial=residual(guess);
            if ~isreal(guess)||~isreal(initial)
                [realResidual,x0,unpack,realScale]=mdemat.common.optimize.realifyResidual(residual,guess(:),scale);
                options.residualScale=realScale;options.derivativeDomain='realified';
                if isfield(options,'jacFun')
                    if isfield(problem,'DerivativeDomain')&&string(problem.DerivativeDomain)=="complexLinear"
                        options.jacFun=@(v)realBlockJacobian(obj.stageJacobian(problem,t,unpack(v),(unpack(v)-base)/a,a,shape));
                    else,options=rmfield(options,'jacFun');end
                end
                solver=mdemat.common.optimize.NewtonKrylovSolver(options);
                [x,stats]=solver.solve(realResidual,x0);Y=unpack(x);stats.Realified=true;
            else
                options.derivativeDomain='real';solver=mdemat.common.optimize.NewtonKrylovSolver(options);
                [Y,stats]=solver.solve(residual,guess);
            end
            r=residual(Y);
            if any(~isfinite(Y))||norm(r./scale)>tolerance
                error('mdemat:dae:StageFailed','The original residual stage failed acceptance.');
            end
            report=struct('Converged',true,'ResidualNorm',norm(r),'ScaledResidualNorm',norm(r./scale),'ResidualScale',scale,'Statistics',stats);
            if isfield(problem,'DifferentialVariables')
                mask=problem.DifferentialVariables(:);
                if ~islogical(mask)||numel(mask)~=numel(guess),error('mdemat:dae:InvalidPartition','DifferentialVariables must partition y.');end
                if isfield(problem,'DifferentialEquations')
                    rows=problem.DifferentialEquations(:);
                    if ~islogical(rows)||numel(rows)~=numel(r),error('mdemat:dae:InvalidPartition','DifferentialEquations must partition residual rows.');end
                    report.DifferentialResidualNorm=norm(r(rows));report.AlgebraicResidualNorm=norm(r(~rows));
                end
            end
        end
        function r=stageResidual(~,problem,t,y,d,shape)
            r=problem.Residual(t,reshape(y,shape),reshape(d,shape));
            if ~isnumeric(r)||numel(r)~=numel(y)||any(~isfinite(r),'all')
                error('mdemat:dae:InvalidResidual','Require one finite residual equation per variable.');
            end
            r=r(:);
        end
        function J=stageJacobian(~,problem,t,y,d,a,shape)
            [Ry,Rd]=problem.Jacobian(t,reshape(y,shape),reshape(d,shape));J=Ry+Rd/a;
        end
    end
    methods (Sealed,Access=protected)
        function report=verifyStage(obj,p,t,a,base,Y,shape,report)
            r=obj.stageResidual(p,t,Y,(Y-base)/a,shape);scale=residualScale(p,numel(Y));
            tolerance=1e-11;if isfield(p,'Tolerance'),tolerance=p.Tolerance;end
            if any(~isfinite(Y),'all')||norm(r./scale)>tolerance
                error('mdemat:dae:StageFailed','The actual residual method stage failed its original equation.');
            end
            report.Converged=true;report.ResidualNorm=norm(r);report.ScaledResidualNorm=norm(r./scale);report.ResidualScale=scale;
        end
    end
    methods (Access=private)
        function [value,info]=advanceAccepted(obj,target)
            try
                if ~obj.Initialized,error('mdemat:dae:NotInitialized','Initialize the integrator before advancing.');end
                if target<=obj.Time,error('mdemat:dae:InvalidStepSize','The endpoint must advance the accepted time.');end
                % The value kernel owns no clock and cannot mutate this tuple.
                [candidate,memory,info]=obj.step(obj.Problem,obj.State,obj.Time,target-obj.Time,obj.Memory);
                obj.validateCandidate(candidate,obj.State);
                obj.validateStepInfo(info);
                memory=obj.promoteMemory(memory,candidate,obj.State);
                obj.validateMemory(memory,candidate,target);
                obj.validateProgress(memory,obj.AcceptedSteps+1,target,obj.InitialTime);
                obj.validateHistoryTransition(memory,candidate);
                report=struct('Status','READY','AcceptedTime',target, ...
                    'AcceptedIndex',obj.AcceptedSteps+1,'InnerReport',info.InnerReport);
            catch failure
                obj.recordFailure(failure);rethrow(failure);
            end
            % Every fallible candidate check precedes publication of this tuple.
            obj.State=candidate;obj.Memory=memory;obj.Time=target;
            obj.AcceptedSteps=obj.AcceptedSteps+1;obj.Status="READY";obj.Report=report;
            value=obj.State;
        end
        function yes=matchesMethodLabel(obj,name,tableau)
            % A convenience label checks selection, never reconstructs a
            % trusted concrete variant's stage formula or declared order.
            declared=mdemat.common.ode.methodData(name,tableau=tableau);
            yes=declared.Name==obj.Definition.Name;
        end
        function problem=bindProblem(obj,problem)
            allowed={'Residual','Jacobian','ResidualScale','Tolerance','MaxIterations','DifferentialVariables','DifferentialEquations','InitialDerivative','Method','Startup','Tableau','DerivativeDomain'};
            if ~all(ismember(fieldnames(problem),allowed))||~isfield(problem,'Residual')|| ...
                    ~isa(problem.Residual,'function_handle')||~isscalar(problem.Residual)
                error('mdemat:dae:InvalidProblem','Declare Residual(t,y,yprime) and supported residual problem fields.');
            end
            if isfield(problem,'Method')
                table=obj.Tableau;if isfield(problem,'Tableau'),table=problem.Tableau;end
                if ~obj.matchesMethodLabel(problem.Method,table)
                    error('mdemat:dae:MethodMismatch','Problem method differs from the integrator configuration.');
                end
            end
            if isfield(problem,'Tableau') && ~isequaln(obj.Definition,mdemat.common.ode.methodData(obj.Method,tableau=problem.Tableau))
                error('mdemat:dae:MethodMismatch','Problem tableau differs from the constructed method.');
            end
            problem.Method=obj.Method;
            if ~isempty(fieldnames(obj.Tableau)),problem.Tableau=obj.Tableau;end
        end
        function adopt(obj,problem,state,time,memory,count,start,identity)
            if ~plainIdentity(identity),error('mdemat:dae:InvalidIdentity','Model identity must contain ordinary numeric/text records, not resources or code.');end
            obj.Problem=problem;obj.State=state;obj.Time=time;obj.Memory=memory;
            obj.AcceptedSteps=count;obj.InitialTime=start;obj.ModelIdentity=identity;
            obj.Initialized=true;obj.Status="READY";obj.Report=struct();
        end
        function memory=captureMemory(obj)
            memory=obj.Memory;
        end
        function validateMethod(obj)
            data=obj.Definition;
            if data.Family~="bdf"&&~(data.Family=="dirk"&&all(diag(data.A)>0)&&data.c(end)==1&&isequal(data.b,data.A(end,:)))
                error('mdemat:dae:UnsupportedMethod','Residual DAEs require BDF or a certified stiffly accurate implicit tableau.');
            end
        end
        function validateInitial(~,problem,state,derivative,time)
            if ~isequal(size(state),size(derivative))
                error('mdemat:dae:InvalidInitialData','Initial state and derivative axes must agree.');
            end
            scale=residualScale(problem,numel(state));
            r=problem.Residual(time,state,derivative);
            tolerance=1e-11;if isfield(problem,'Tolerance'),tolerance=problem.Tolerance;end
            validateattributes(tolerance,{'numeric'},{'real','finite','scalar','positive'});
            if ~isnumeric(r)||numel(r)~=numel(state)||any(~isfinite(r),'all')||norm(r(:)./scale(:))>tolerance
                error('mdemat:dae:InconsistentInitialData','Call consistentInitial explicitly to construct a consistent initial pair.');
            end
        end
        function recordFailure(obj,failure)
            if mdemat.common.execution.isStopped(failure)
                obj.Status="PARTIAL";control=mdemat.common.execution.currentControl();
                if ~isempty(control)&&~isempty(control.ProcessReports),obj.Report=control.ProcessReports{end};end
                return
            end
            obj.Status="FAILED";
            obj.Report=struct('Status','FAILED','Reason','Exception', ...
                'AcceptedTime',obj.Time,'AcceptedIndex',obj.AcceptedSteps, ...
                'StateAvailable',obj.Initialized, ...
                'Error',struct('Identifier',failure.identifier,'Message',failure.message));
        end
        function validateHistoryTransition(obj,memory,candidate)
            times=obj.Time;history={obj.State};
            if ~isempty(obj.Memory)
                times=[times,obj.Memory.Times];history=[history,obj.Memory.History];
            end
            times=times(1:min(obj.Definition.Steps,numel(times)));
            history=history(1:min(obj.Definition.Steps-1,numel(history)));
            valid=isequal(memory.Times,times)&&numel(history)==numel(memory.History);
            for k=1:numel(history)
                valid=valid&&isequaln(memory.History{k},cast(history{k},'like',candidate));
            end
            if ~valid
                error('mdemat:dae:InvalidContinuation','A stage cannot replace the owner''s accepted history or epochs.');
            end
        end
        function validateCandidate(~,candidate,accepted,preserveShape)
            if nargin<4,preserveShape=true;end
            if ~isfloat(candidate)||numel(candidate)~=numel(accepted)|| ...
                    (preserveShape&&~isequal(size(candidate),size(accepted)))|| ...
                    (isa(accepted,'double')&&~isa(candidate,'double'))||any(~isfinite(candidate),'all')
                error('mdemat:dae:InvalidEvolution', ...
                    'A candidate must preserve coefficient axes and cannot lower their precision.');
            end
        end
        function validateStepInfo(~,info)
            if ~isstruct(info)||~isscalar(info)||~all(isfield(info,{'Accepted','InnerReport'}))|| ...
                    ~islogical(info.Accepted)||~isscalar(info.Accepted)|| ...
                    ~isstruct(info.InnerReport)||~isscalar(info.InnerReport)
                error('mdemat:dae:InvalidStepReport','A numerical step must return scalar acceptance and inner-report records.');
            end
            if ~info.Accepted
                error('mdemat:dae:RejectedStep','The candidate was not accepted; the previous endpoint is retained.');
            end
        end
        function memory=promoteMemory(~,memory,candidate,accepted)
            % A precision/complex promotion also applies to retained history.
            if ~isstruct(memory)||~isscalar(memory)||~isfield(memory,'History')||~iscell(memory.History)
                error('mdemat:dae:InvalidContinuation','The numerical step returned invalid method memory.');
            end
            for k=1:numel(memory.History)
                value=memory.History{k};
                if ~isfloat(value)||~isequal(size(value),size(candidate))||any(~isfinite(value),'all')
                    error('mdemat:dae:InvalidContinuation','Retained histories must match the finite accepted coefficient axes.');
                end
                memory.History{k}=cast(value,'like',candidate);
            end
            if ~isfield(memory,'Derivative')||~isfloat(memory.Derivative)|| ...
                    ~isequal(size(memory.Derivative),size(candidate))||any(~isfinite(memory.Derivative),'all')
                error('mdemat:dae:InvalidContinuation','A residual method needs its finite accepted derivative.');
            end
            memory.Derivative=cast(memory.Derivative,'like',candidate);
        end
        function record=importSnapshot(obj,record)
            if isfield(record,'Version')&&isequal(record.Version,1)&&~isfield(record,'Algorithm')
                obj.requireBuiltinIdentity();record.Version=2;record.Algorithm=obj.methodIdentity();
            end
        end
        function record=importContinuation(obj,record)
            if isfield(record,'MethodIdentity')&&~isfield(record.MethodIdentity,'Algorithm')
                obj.requireBuiltinIdentity();record.MethodIdentity.Algorithm=obj.methodIdentity();
            end
        end
        function requireBuiltinIdentity(obj)
            catalog=mdemat.common.dae.methodCatalog();
            if ~ismember(string(class(obj)),"mdemat.common.dae."+[catalog.ClassName])
                error('mdemat:dae:MethodMismatch','A historical standard record cannot become an unknown derived method.');
            end
        end
        function requireIdle(obj)
            if obj.Running,error('mdemat:dae:RunInProgress','A running integrator cannot be reset, rebound or reentered.');end
        end
        function endRun(obj)
            obj.Running=false;
        end
        function validateResume(obj,record,interval)
            if isempty(fieldnames(record)),return;end
            if ~all(isfield(record,{'State','MethodState','Time','AcceptedIndex'}))
                error('mdemat:dae:InvalidContinuation','Continuation needs accepted state, time, count and method history.');
            end
            state=record.State;time=record.Time;
            if ~isfloat(state)||isempty(state)||any(~isfinite(state),'all')|| ...
                    ~isnumeric(time)||~isreal(time)||~isscalar(time)||~isfinite(time)||time<interval(1)||time>interval(2)
                error('mdemat:dae:InvalidContinuation','Continuation state and accepted epoch must be finite numerical data on the requested interval.');
            end
            obj.validateMemory(record.MethodState,state,time);
            obj.validateProgress(record.MethodState,record.AcceptedIndex,time,interval(1));
        end
        function validateProgress(obj,memory,count,time,start)
            if ~isnumeric(count)||~isreal(count)||~isscalar(count)||~isfinite(count)||count<0||count~=fix(count)|| ...
                    (count==0&&(time~=start||~isempty(memory)))|| ...
                    (count>0&&(time<=start||isempty(memory)||numel(memory.Times)~=min(count,obj.Definition.Steps)))
                error('mdemat:dae:InvalidContinuation','Accepted count, time and method history disagree.');
            end
        end
        function validateMemory(obj,memory,state,time)
            if isempty(memory),return;end
            required={'Type','Version','Method','Shape','Times','History','Derivative'};
            valid=isstruct(memory)&&isscalar(memory)&&isequal(sort(fieldnames(memory)),sort(required(:)));
            if valid
                valid=isequal(string(memory.Type),"mdemat.residualDaeMethod")&&isequal(memory.Version,1)&& ...
                    isequaln(memory.Method,obj.Definition)&&isequal(memory.Shape,size(state))&&iscell(memory.History)&& ...
                    isnumeric(memory.Times)&&isreal(memory.Times)&&isrow(memory.Times)&&all(isfinite(memory.Times),'all')&& ...
                    numel(memory.Times)>=1&&numel(memory.Times)<=obj.Definition.Steps&& ...
                    all(memory.Times<time,'all')&&all(diff(memory.Times)<0,'all')&& ...
                    isfloat(memory.Derivative)&&isequal(size(memory.Derivative),size(state))&&all(isfinite(memory.Derivative),'all')&& ...
                    numel(memory.History)==min(numel(memory.Times),obj.Definition.Steps-1);
            end
            if valid
                for k=1:numel(memory.History)
                    value=memory.History{k};valid=valid&&isfloat(value)&&isequal(size(value),size(state))&&all(isfinite(value),'all');
                end
            end
            if ~valid,error('mdemat:dae:InvalidContinuation','Method history, shape, chronological order or derivative is invalid.');end
        end
    end
end


function yes=plainIdentity(value)
if isnumeric(value)||islogical(value)||ischar(value)||isstring(value)
    yes=true;
elseif iscell(value)
    yes=all(cellfun(@plainIdentity,value),'all');
elseif isstruct(value)
    yes=all(cellfun(@plainIdentity,struct2cell(value)),'all');
else
    yes=false;
end
end

function A=realBlockJacobian(J)
A=[real(J),-imag(J);imag(J),real(J)];
end
