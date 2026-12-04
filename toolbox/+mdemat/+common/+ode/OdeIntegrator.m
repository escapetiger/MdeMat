classdef (Abstract) OdeIntegrator < handle
    %ODEINTEGRATOR Own an ordinary M(t)*u'=f(t,u) numerical trajectory.
    %   The first state axis contains coefficients; trailing axes are fields.
    %   initialize starts a new run. advance commits one successful endpoint
    %   atomically and retains its numerical factors and required BDF history.
    %   solve starts a fresh run unless an explicit continuation is supplied.
    %   snapshot omits disposable factors and code; restore rebinds problem.
    %   This class has no State/Scheme superclass or equation-independent base.
    %   rhs may optionally return a nonnegative pre-cancellation magnitude.
    %   Legacy single-output overrides retain their original residual policy.
    properties (SetAccess=private)
        Method
        Time = []
        State = []
        AcceptedSteps = 0
        Status = "UNINITIALIZED"
        Report = struct()
    end
    properties (Dependent,SetAccess=private)
        Order
        Family
    end
    properties (Access=private)
        Tableau
        Problem = struct()
        Memory = []
        InitialTime = []
        ModelIdentity = struct()
        Initialized = false
        Running = false
        RhsHasMagnitude = true
    end
    properties (Access=protected)
        Definition
        AlgorithmVersion = 1
        EvaluationCounts = [0,0]
    end
    methods
        function obj=OdeIntegrator(definition)
            arguments
                definition (1,1) struct
            end
            obj.Definition=definition;obj.Method=definition.Name;
            metadata=metaclass(obj);methods=metadata.MethodList;
            index=find(strcmp({methods.Name},'rhs'),1);outputs=methods(index).OutputNames;
            obj.RhsHasMagnitude=numel(outputs)>1||any(strcmp(outputs,'varargout'));
            obj.Tableau=struct();
            if ismember(definition.Name,["exrk","dirk","imexrk"])
                obj.Tableau=rmfield(definition,{'Name','Family','Steps'});
            end
        end

        function [candidate,work,info]=applySubflow(obj,problem,state,time,stepSize,work)
            %APPLYSUBFLOW Actual method formula at (t,h), without clock commitment.
            % Positive h is independent of rounded physical timestamp labels.
            if nargin<6,work=[];end
            obj.requireIdle();obj.Running=true;guard=onCleanup(@()obj.endRun());
            problem=obj.bindProblem(problem);obj.EvaluationCounts=[0,0];
            [candidate,work,info]=obj.step(problem,state,time,stepSize,work);
            obj.validateCandidate(candidate,state);
            obj.validateStepInfo(info);
            work=obj.promoteMemory(work,candidate,state);
            clear guard
        end
        function saved=captureSubflow(~,work)
            % Accepted subflow memory is a value record; factors are disposable.
            saved=mdemat.common.ode.captureMethod(work);
            if ~plainIdentity(saved)
                error('mdemat:ode:InvalidContinuation','Subflow memory must contain plain mathematical values.');
            end
        end
        function value=get.Order(obj),value=obj.Definition.Order;end
        function value=get.Family(obj),value=obj.Definition.Family;end
        function value=configuration(obj)
            value=struct('Method',obj.Definition,'Algorithm',obj.methodIdentity());
        end
        function identity=methodIdentity(obj)
            identity=struct('Class',class(obj),'Version',obj.AlgorithmVersion, ...
                'Parameters',obj.algorithmParameters());
        end

        function initialize(obj,problem,initial,time,options)
            arguments
                obj
                problem (1,1) struct
                initial {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
                time (1,1) double {mustBeReal,mustBeFinite}
                options.modelIdentity (1,1) struct = struct()
            end
            obj.requireIdle();problem=obj.bindProblem(problem);
            obj.adopt(problem,initial,time,[],0,time,options.modelIdentity);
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

        function [final,report,continuation]=solve(obj,problem,initial,interval,options)
            arguments
                obj
                problem (1,1) struct
                initial {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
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
            obj.requireIdle();
            try
                problem=obj.bindProblem(problem);
                if ~plainIdentity(options.modelIdentity)
                    error('mdemat:ode:InvalidIdentity','Model identity must be ordinary numeric/text data, without resources or code.');
                end
                options.continuation=obj.importContinuation(options.continuation);
                obj.validateResume(options.continuation,interval);
                if strlength(options.method)>0 && ~obj.matchesMethodLabel(options.method,obj.Tableau)
                    error('mdemat:ode:MethodMismatch','The solve method must match the constructed integrator.');
                end
                identity=struct('ProblemForm',"ordinary-derivative",'Method',obj.Definition,'Algorithm',obj.methodIdentity());
                if isfield(problem,'Startup'),identity.Startup=problem.Startup;end
                index=0;
                if ~isempty(fieldnames(options.continuation)) && isfield(options.continuation,'AcceptedIndex')
                    index=options.continuation.AcceptedIndex;
                end
                adopted=false;
                stepper=struct('Prepare',@prepare,'Advance',@advanceOwned, ...
                    'DelegatedClock',@(~)obj.Time,'Capture',@captureRun);
                obj.Running=true;guard=onCleanup(@()obj.endRun());
                [final,report,continuation]=mdemat.common.execution.evolve(problem,initial,interval,stepper, ...
                    stepSize=options.dt,continuation=options.continuation,maxAcceptedSteps=options.maxAcceptedSteps, ...
                    observer=options.observer,sample=options.sample,assess=options.assess,stop=options.stop, ...
                    runtime=options.runtime,checkpoint=options.checkpoint,modelIdentity=options.modelIdentity,methodIdentity=identity, ...
                    history=options.history,maxHistory=options.maxHistory,onFailure=options.onFailure,onOutputFailure=options.onOutputFailure);
                if ~adopted
                    if isfield(report,'Error')&&isfield(report.Error,'Identifier')&&~isempty(report.Error.Identifier)
                        error(report.Error.Identifier,'%s',report.Error.Message);
                    end
                    error('mdemat:ode:PreparationFailed','The integrator did not adopt a new accepted state.');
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
                if ~adopted,error('mdemat:ode:PreparationFailed','No new accepted method memory exists.');end
                memory=obj.captureMemory();
            end
            function [u,work,info]=advanceOwned(~,accepted,ends,~)
                if obj.Time~=ends(1)||~isequaln(obj.State,accepted)
                    error('mdemat:ode:AcceptedStateMismatch','Driver and owned accepted state differ.');
                end
                [u,info]=obj.advanceAccepted(ends(2));work=[];
            end
        end

        function record=snapshot(obj)
            if ~obj.Initialized,error('mdemat:ode:NotInitialized','No accepted state is available.');end
            record=struct('Format','mdemat.odeIntegrator','Version',2,'Method',obj.Definition,'Algorithm',obj.methodIdentity(), ...
                'Time',obj.Time,'InitialTime',obj.InitialTime,'State',obj.State, ...
                'MethodState',obj.captureMemory(),'AcceptedSteps',obj.AcceptedSteps,'ModelIdentity',obj.ModelIdentity);
        end

        function restore(obj,problem,record,options)
            arguments
                obj
                problem (1,1) struct
                record (1,1) struct
                options.modelIdentity (1,1) struct = struct()
            end
            obj.requireIdle();problem=obj.bindProblem(problem);
            record=obj.importSnapshot(record);
            required={'Format','Version','Method','Algorithm','Time','InitialTime','State','MethodState','AcceptedSteps','ModelIdentity'};
            valid=isequal(sort(fieldnames(record)),sort(required(:)))&& ...
                isequal(record.Format,'mdemat.odeIntegrator')&&isequal(record.Version,2)&&isequaln(record.Algorithm,obj.methodIdentity())&& ...
                isequaln(record.Method,obj.Definition)&&isequaln(record.ModelIdentity,options.modelIdentity);
            if ~valid,error('mdemat:ode:InvalidSnapshot','Snapshot method, model or schema differs.');end
            validateattributes(record.State,{'single','double'},{'finite','nonempty'});
            validateattributes(record.Time,{'double'},{'real','finite','scalar'});
            validateattributes(record.InitialTime,{'double'},{'real','finite','scalar','<=',record.Time});
            validateattributes(record.AcceptedSteps,{'double'},{'real','finite','scalar','integer','nonnegative'});
            obj.validateMemory(record.MethodState,record.State,record.Time);
            obj.validateProgress(record.MethodState,record.AcceptedSteps,record.Time,record.InitialTime);
            obj.adopt(problem,record.State,record.Time,record.MethodState,record.AcceptedSteps,record.InitialTime,options.modelIdentity);
        end

        function reset(obj)
            obj.requireIdle();obj.Problem=struct();obj.Memory=[];obj.State=[];obj.Time=[];
            obj.InitialTime=[];obj.AcceptedSteps=0;obj.ModelIdentity=struct();
            obj.Initialized=false;obj.Status="UNINITIALIZED";obj.Report=struct();
        end
    end
    methods (Abstract,Access=protected)
        [candidate,work,info]=step(obj,problem,state,time,stepSize,work)
    end
    methods (Access=protected)
        function parameters=algorithmParameters(~)
            parameters=struct();
        end
        function [u,work]=prepareStep(obj,accepted,time,h,work)
            validateattributes(accepted,{'single','double'},{'finite','nonempty'});
            validateattributes(time,{'double'},{'real','finite','scalar'});
            validateattributes(h,{'double'},{'real','finite','positive','scalar'});
            if ~isfinite(time+h),error('mdemat:ode:InvalidStepSize','The subflow endpoint must remain finite.');end
            if isempty(work)
                work=struct('Type',"mdemat.ordinaryMethod",'Version',1,'Method',obj.Definition, ...
                    'Shape',size(accepted),'Times',zeros(1,0),'History',{{}},'Cache',{{}});
            elseif ~isstruct(work)||~isscalar(work)||~isfield(work,'Type')|| ...
                    work.Type~="mdemat.ordinaryMethod"||~isequaln(work.Method,obj.Definition)||~isequal(work.Shape,size(accepted))
                error('mdemat:ode:InvalidContinuation','Method and coefficient axes must match the method memory.');
            end
            u=reshape(accepted,size(accepted,1),[]);
        end
        function [candidate,work,info]=completeStep(obj,result,accepted,time,work,cache,reports)
            obj.validateCandidate(result,accepted,false);candidate=reshape(result,size(accepted));
            keep=max(0,obj.Definition.Steps-1);
            work.History=[{accepted},work.History];work.History=work.History(1:min(keep,numel(work.History)));
            work.Times=[time,work.Times];work.Times=work.Times(1:min(obj.Definition.Steps,numel(work.Times)));
            work.Cache=cache;
            info=struct('Accepted',true,'InnerReport',struct('Method',obj.Method,'Order',obj.Definition.Order, ...
                'RhsEvaluations',obj.EvaluationCounts(1),'MassEvaluations',obj.EvaluationCounts(2),'StageReports',{reports}));
        end
        function [M,cache]=mass(obj,problem,t,count,prototype,cache)
            obj.EvaluationCounts(2)=obj.EvaluationCounts(2)+1;
            if ~isfield(problem,'Mass')||isempty(problem.Mass)
                M=speye(count);
            elseif isa(problem.Mass,'function_handle')
                M=problem.Mass(t);
            else
                M=problem.Mass;
            end
            valid=isfloat(M)&&isequal(size(M),[count,count]);
            if valid
                % Implicit sparse zeros are finite. ISFINITE(M) would make
                % an N-by-N logical mask even for a diagonal mass matrix.
                coefficients=M;
                if issparse(M),coefficients=nonzeros(M);end
                valid=~any(~isfinite(coefficients),'all');
            end
            if ~valid
                error('mdemat:ode:InvalidMass','Mass must be finite and square on the coefficient axis.');
            end
            % Certification includes zero RHS cases; no condition-number cutoff.
            [~,cache]=mdemat.common.ode.factorSolve(M,zeros(count,0,'like',prototype),cache,2*max(1,numel(obj.Definition.c))+4,"mass");
        end
        function [f,magnitude]=rhs(obj,problem,t,y,shape,part)
            obj.EvaluationCounts(1)=obj.EvaluationCounts(1)+1;
            f=zeros(size(y),'like',y);z=reshape(y,shape);
            measure=nargout>1;if measure,magnitude=zeros(size(y));end
            if part=="all"
                keys={'Rhs','Source','Implicit','Explicit'};
            elseif part=="implicit"
                keys={'Implicit'};
            else
                keys={'Explicit','Rhs','Source'};
            end
            if part~="explicit"&&isfield(problem,'Linear')&&~isempty(problem.Linear)
                L=problem.Linear;if isa(L,'function_handle'),L=L(t);end
                f=f+L*y;
                if measure,magnitude=finitePositiveScale(magnitude+componentMagnitude(L)*componentMagnitude(y));end
            end
            for q=1:numel(keys)
                key=keys{q};if ~isfield(problem,key)||isempty(problem.(key)),continue;end
                action=problem.(key);
                if isa(action,'function_handle')
                    if strcmp(key,'Source'),v=action(t);else,v=action(t,z);end
                else
                    v=action;
                end
                if numel(v)~=numel(y)||any(~isfinite(v),'all')
                    error('mdemat:ode:InvalidRhs','Each RHS term must preserve finite coefficient axes.');
                end
                f=f+reshape(v,size(y));
                if measure,magnitude=finitePositiveScale(magnitude+componentMagnitude(reshape(v,size(y))));end
            end
        end
        function [Y,cache,report]=solveImplicitStage(obj,problem,t,a,base,guess,shape,cache,index,part,M)
            nonlinear=(isfield(problem,'Rhs')&&~isempty(problem.Rhs)&&part=="all")|| ...
                (isfield(problem,'Explicit')&&~isempty(problem.Explicit)&&part=="all")|| ...
                (isfield(problem,'Implicit')&&~isempty(problem.Implicit));
            tolerance=1e-11;if isfield(problem,'NonlinearTolerance'),tolerance=problem.NonlinearTolerance;end
            limit=30;if isfield(problem,'NonlinearMaxIterations'),limit=problem.NonlinearMaxIterations;end
            validateattributes(tolerance,{'numeric'},{'real','finite','positive','scalar'});
            validateattributes(limit,{'numeric'},{'real','finite','integer','positive','scalar'});
            residual=@(y)obj.stageResidual(problem,t,a,base,reshape(y,size(guess)),shape,part,M);
            [initial,scale]=residual(guess);zero=scale==0;scale(zero)=1;
            if isfield(problem,'SolveStage')&&~isempty(problem.SolveStage)
                Y=problem.SolveStage(t,a,reshape(base,shape),reshape(guess,shape));stats=struct();
            elseif ~nonlinear
                f0=obj.rhs(problem,t,zeros(size(guess),'like',guess),shape,part);
                A=M;
                if isfield(problem,'Linear')&&~isempty(problem.Linear)
                    L=problem.Linear;if isa(L,'function_handle'),L=L(t);end
                    A=A-a*L;
                end
                [Y,cache]=obj.solveLinearStage(A,base+a*f0,cache,index);stats=struct();
            elseif norm(initial./scale)<=tolerance,Y=guess;stats=struct();
            else
                % Inner forcing and linear certificates use this same frozen
                % row-scaled norm (no extra preconditioner is introduced here).
                % Use a tenth of the outer tolerance as the absolute inner
                % target, avoiding eta*norm(r) below noise near convergence.
                % The outer stopping test and final stage verification keep
                % the original tolerance; an inner certificate is not a solve.
                innerBudget=.1*tolerance;
                controls=struct('fTol',tolerance,'residualScale',scale,'xTol',eps(class(guess)), ...
                    'maxIter',limit,'differenceScheme','central4', ...
                    'forcing',struct('absoluteTolerance',innerBudget), ...
                    'krylovOpts',struct('absoluteTolerance',innerBudget));
                if ~isreal(guess)||~isreal(initial)||~isreal(M)
                    [realResidual,x0,unpack,realScale]=mdemat.common.optimize.realifyResidual(residual,guess(:),scale);
                    controls.residualScale=realScale;controls.derivativeDomain='realified';
                    solver=mdemat.common.optimize.NewtonKrylovSolver(controls);
                    [x,stats]=solver.solve(realResidual,x0);Y=unpack(x);stats.Realified=true;
                else
                    controls.derivativeDomain='real';solver=mdemat.common.optimize.NewtonKrylovSolver(controls);
                    [Y,stats]=solver.solve(residual,guess(:));
                end
            end
            Y=reshape(Y,size(guess));report=struct('NonlinearStatistics',stats);
            report=obj.verifyImplicitStage(problem,t,a,base,guess,Y,shape,part,M,report);
        end
        function [r,scale]=stageResidual(obj,problem,t,a,base,y,shape,part,M)
            term=M*y;force=a*obj.rhs(problem,t,y,shape,part);r=term-base-force;r=r(:);
            if nargout>1
                scale=max(max(abs(real(term)),abs(imag(term))),max(abs(real(base)),abs(imag(base))));
                scale=max(scale,max(abs(real(force)),abs(imag(force))));scale=double(scale(:));
            end
        end
        function [Y,cache]=solveLinearStage(~,A,b,cache,index)
            [Y,cache]=mdemat.common.ode.factorSolve(A,b,cache,index);
        end
    end
    methods (Sealed,Access=protected)
        function report=verifyImplicitStage(obj,p,t,a,base,guess,Y,shape,part,M,report)
            nonlinear=(isfield(p,'Rhs')&&~isempty(p.Rhs)&&part=="all")|| ...
                (isfield(p,'Explicit')&&~isempty(p.Explicit)&&part=="all")|| ...
                (isfield(p,'Implicit')&&~isempty(p.Implicit));
            if nonlinear||~obj.RhsHasMagnitude
                % Keep the original Newton residual scaling and unit contract.
                [~,scale]=obj.stageResidual(p,t,a,base,guess,shape,part,M);
                r=obj.stageResidual(p,t,a,base,Y,shape,part,M);
            else
                % Componentwise linear backward error must account for the
                % dot products before cancellation. Evaluate each callback
                % once and use the candidate, never an arbitrarily large guess.
                [force,bound]=obj.rhs(p,t,Y,shape,part);
                r=M*Y-base-a*force;r=r(:);
                scale=finitePositiveScale(componentMagnitude(M)*componentMagnitude(Y)+ ...
                    componentMagnitude(base)+abs(a)*bound);scale=double(scale(:));
            end
            zero=scale==0;scale(zero)=1;
            tolerance=1e-11;if isfield(p,'NonlinearTolerance'),tolerance=p.NonlinearTolerance;end
            scaled=norm(r./scale);
            if any(~isfinite(Y),'all')||any(~isfinite(scale))||~isfinite(scaled)||scaled>tolerance||any(r(zero)~=0)
                error('mdemat:ode:NonlinearStageFailed','The actual method stage failed its original scaled residual.');
            end
            report.Converged=true;report.ResidualNorm=norm(r);report.ScaledResidualNorm=scaled;
            report.ResidualScale=scale;report.ScaledTolerance=tolerance;
        end
    end
    methods (Access=private)
        function [value,info]=advanceAccepted(obj,target)
            try
                if ~obj.Initialized,error('mdemat:ode:NotInitialized','Initialize the integrator before advancing.');end
                if target<=obj.Time,error('mdemat:ode:InvalidStepSize','The endpoint must advance the accepted time.');end
                % The value kernel owns no clock and cannot mutate this tuple.
                obj.EvaluationCounts=[0,0];
                [candidate,memory,info]=obj.step(obj.Problem,obj.State,obj.Time,target-obj.Time,obj.Memory);
                obj.validateCandidate(candidate,obj.State);
                obj.validateStepInfo(info);
                memory=obj.promoteMemory(memory,candidate,obj.State);
                obj.validateMemory(mdemat.common.ode.captureMethod(memory),candidate,target);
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
            allowed={'Rhs','Mass','Linear','Source','Implicit','Explicit','Method','Tableau','Startup','SolveStage','NonlinearTolerance','NonlinearMaxIterations','DerivativeDomain'};
            if ~all(ismember(fieldnames(problem),allowed)),error('mdemat:ode:InvalidProblem','Unknown ordinary differential problem fields.');end
            if isfield(problem,'Method')
                table=obj.Tableau;if isfield(problem,'Tableau'),table=problem.Tableau;end
                if ~obj.matchesMethodLabel(problem.Method,table)
                    error('mdemat:ode:MethodMismatch','Problem method differs from the integrator configuration.');
                end
            end
            if isfield(problem,'Tableau') && ~isequaln(obj.Definition,mdemat.common.ode.methodData(obj.Method,tableau=problem.Tableau))
                error('mdemat:ode:MethodMismatch','Problem tableau differs from the constructed method.');
            end
            problem.Method=obj.Method;
            if ~isempty(fieldnames(obj.Tableau)),problem.Tableau=obj.Tableau;end
        end
        function adopt(obj,problem,state,time,memory,count,start,identity)
            if ~plainIdentity(identity),error('mdemat:ode:InvalidIdentity','Model identity must contain ordinary numeric/text records, not resources or code.');end
            obj.Problem=problem;obj.State=state;obj.Time=time;obj.Memory=memory;
            obj.AcceptedSteps=count;obj.InitialTime=start;obj.ModelIdentity=identity;
            obj.Initialized=true;obj.Status="READY";obj.Report=struct();
        end
        function memory=captureMemory(obj)
            memory=mdemat.common.ode.captureMethod(obj.Memory);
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
                error('mdemat:ode:InvalidContinuation','A stage cannot replace the owner''s accepted history or epochs.');
            end
        end
        function validateCandidate(~,candidate,accepted,preserveShape)
            if nargin<4,preserveShape=true;end
            if ~isfloat(candidate)||numel(candidate)~=numel(accepted)|| ...
                    (preserveShape&&~isequal(size(candidate),size(accepted)))|| ...
                    (isa(accepted,'double')&&~isa(candidate,'double'))||any(~isfinite(candidate),'all')
                error('mdemat:ode:InvalidEvolution', ...
                    'A candidate must preserve coefficient axes and cannot lower their precision.');
            end
        end
        function validateStepInfo(~,info)
            if ~isstruct(info)||~isscalar(info)||~all(isfield(info,{'Accepted','InnerReport'}))|| ...
                    ~islogical(info.Accepted)||~isscalar(info.Accepted)|| ...
                    ~isstruct(info.InnerReport)||~isscalar(info.InnerReport)
                error('mdemat:ode:InvalidStepReport','A numerical step must return scalar acceptance and inner-report records.');
            end
            if ~info.Accepted
                error('mdemat:ode:RejectedStep','The candidate was not accepted; the previous endpoint is retained.');
            end
        end
        function memory=promoteMemory(~,memory,candidate,accepted)
            % A precision/complex promotion also applies to retained history.
            if ~isstruct(memory)||~isscalar(memory)||~isfield(memory,'History')||~iscell(memory.History)
                error('mdemat:ode:InvalidContinuation','The numerical step returned invalid method memory.');
            end
            for k=1:numel(memory.History)
                value=memory.History{k};
                if ~isfloat(value)||~isequal(size(value),size(candidate))||any(~isfinite(value),'all')
                    error('mdemat:ode:InvalidContinuation','Retained histories must match the finite accepted coefficient axes.');
                end
                memory.History{k}=cast(value,'like',candidate);
            end
            if ~isfield(memory,'Cache')||~iscell(memory.Cache)
                error('mdemat:ode:InvalidContinuation','Ordinary method caches must be a cell workspace.');
            end
            if isfield(memory,'Cache')&&(~strcmp(class(candidate),class(accepted))||isreal(candidate)~=isreal(accepted))
                memory.Cache={};
            end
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
            entry=mdemat.common.ode.methodCatalog();known="mdemat.common.ode."+[entry.ClassName];
            if ~ismember(string(class(obj)),known)
                error('mdemat:ode:MethodMismatch','A historical built-in record cannot become an unknown derived algorithm.');
            end
        end
        function requireIdle(obj)
            if obj.Running,error('mdemat:ode:RunInProgress','A running integrator cannot be reset, rebound or reentered.');end
        end
        function endRun(obj)
            obj.Running=false;
        end
        function validateResume(obj,record,interval)
            if isempty(fieldnames(record)),return;end
            if ~all(isfield(record,{'State','MethodState','Time','AcceptedIndex'}))
                error('mdemat:ode:InvalidContinuation','Continuation needs accepted state, time, count and method history.');
            end
            state=record.State;time=record.Time;
            if ~isfloat(state)||isempty(state)||any(~isfinite(state),'all')|| ...
                    ~isnumeric(time)||~isreal(time)||~isscalar(time)||~isfinite(time)||time<interval(1)||time>interval(2)
                error('mdemat:ode:InvalidContinuation','Continuation state and accepted epoch must be finite numerical data on the requested interval.');
            end
            obj.validateMemory(record.MethodState,state,time);
            obj.validateProgress(record.MethodState,record.AcceptedIndex,time,interval(1));
        end
        function validateProgress(obj,memory,count,time,start)
            if ~isnumeric(count)||~isreal(count)||~isscalar(count)||~isfinite(count)||count<0||count~=fix(count)|| ...
                    (count==0&&(time~=start||~isempty(memory)))|| ...
                    (count>0&&(time<=start||isempty(memory)||numel(memory.Times)~=min(count,obj.Definition.Steps)))
                error('mdemat:ode:InvalidContinuation','Accepted count, time and method history disagree.');
            end
        end
        function validateMemory(obj,memory,state,time)
            if isempty(memory),return;end
            required={'Type','Version','Method','Shape','Times','History','Cache'};
            valid=isstruct(memory)&&isscalar(memory)&&isequal(sort(fieldnames(memory)),sort(required(:)));
            if valid
                valid=isequal(string(memory.Type),"mdemat.ordinaryMethod")&&isequal(memory.Version,1)&& ...
                    isequaln(memory.Method,obj.Definition)&&isequal(memory.Shape,size(state))&&iscell(memory.History)&& ...
                    isnumeric(memory.Times)&&isreal(memory.Times)&&isrow(memory.Times)&&all(isfinite(memory.Times),'all')&& ...
                    numel(memory.Times)>=1&&numel(memory.Times)<=obj.Definition.Steps&& ...
                    all(memory.Times<time,'all')&&all(diff(memory.Times)<0,'all')&&iscell(memory.Cache)&&isempty(memory.Cache)&& ...
                    numel(memory.History)==min(numel(memory.Times),obj.Definition.Steps-1);
            end
            if valid
                for k=1:numel(memory.History)
                    value=memory.History{k};valid=valid&&isfloat(value)&&isequal(size(value),size(state))&&all(isfinite(value),'all');
                end
            end
            if ~valid,error('mdemat:ode:InvalidContinuation','Method history, shape, chronological order or snapshot cache is invalid.');end
        end
    end
end

function value=componentMagnitude(value)
% A conservative magnitude avoids overflowing abs(complex(realmax,realmax)).
% It is <= the Euclidean modulus, so this scale makes acceptance stricter.
if isreal(value),value=abs(value);
else,value=max(abs(real(value)),abs(imag(value)));end
end
function value=finitePositiveScale(value)
% Positive sums/products may exceed representable range. A finite cap is a
% lower bound on that exact positive scale; it cannot turn r/Inf into zero.
overflow=isinf(value)&value>0;value(overflow)=realmax(class(value));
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
