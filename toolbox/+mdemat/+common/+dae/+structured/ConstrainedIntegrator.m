classdef ConstrainedIntegrator < handle
    % CONSTRAINEDINTEGRATOR Product-mass and constraint residual-stage workspace.
    %
    %   ConstrainedIntegrator provides a common interface and shared functionality
    %   for structured mass and constraint integration methods. The base class
    %   manages solution history, timeline operations and linear system solving
    %   infrastructure. Concrete integrators must implement the abstract
    %   methods for specific integration schemes.
    %
    %   The workspace uses the product-mass/constraint equation
    %   in the form:
    %
    %   \f[
    %     \frac{\mathrm{d}(Mu)}{\mathrm{d}t} = Lu + F(u) + S(t),
    %   \f]
    %
    %   where \f$M\f$ is a mass operator, \f$L\f$ is a linear operator,
    %   \f$F(u)\f$ is a nonlinear operator, and \f$S(t)\f$ is a source
    %   term. Any of these terms can be empty. In particular, M = [] means
    %   the mass operator reduces to an identity operator; {L, F, S} = []
    %   means they vanish from the equation.
    %
    %   Ordinary constant mass is a special case. A time-only M(t) uses
    %   the conserved-product convention; common.ode integrators instead
    %   solve M(t)*uprime=f. Moving-space histories are explicit numerical
    %   actions declared by custom.sldg.transferEquation,
    %   never inferred from the arity of an M callback.
    %
    %   Augmented methods distinguish differential u from appended algebraic
    %   multipliers lambda: d(Mu)/dt = L u + P lambda + F + S,
    %   A u + B lambda = C. RK recovery requires solvable B unless the
    %   accepted state is the final stiffly accurate augmented stage. BE/BDF
    %   instead solve their full augmented stage system. This interface does
    %   not claim a general higher-index DAE algorithm.
    %
    % See also:
    %   mdemat.common.dae.structured.BeIntegrator, mdemat.common.dae.structured.BdfIntegrator,
    %   mdemat.common.dae.structured.DirkIntegrator, mdemat.common.dae.structured.ExrkIntegrator
    
    properties (SetAccess = private)
        NSteps % Number of accepted histories required by the method
        NStages % Number of numerical stages
    end

    properties (SetAccess = protected)
        Time % Ordinary Initial/Final/Now/Next/Count value; Next is prepared
        AcceptedStepSizes % Newest-first accepted increments, zero-padded
    end

    properties (Dependent)
        StepSize % Prepared macro increment, zero when unprepared
        IsFinished % True immediately at the final accepted endpoint
    end

    properties (SetAccess=protected)
        U0 % Cell array of solution history
        MLhs % Left-hand side mass term
        MRhs % Right-hand side mass term(s)
        Solver % Stage-specific linear solvers
        SolveReports = {} % Latest stage nonlinear residual reports
    end

    properties
        NonlinearTolerance (1, 1) double {mustBeReal, mustBeFinite, mustBePositive} = 1e-11 % Dimensionless residual in frozen equation-row units
        NonlinearMaxIterations (1, 1) double {mustBeReal, mustBeFinite, mustBePositive, mustBeInteger} = 30 % Newton iteration limit
    end

    properties (Access = private)
        EvaluationStart = [] % Scoped subflow epoch, separate from accepted Time
        SubflowRunning = false
        RuntimeBusy = false
        NumericalRunning = false
        NumericalAccepted = false
        NumericalBefore = []
        NumericalIdentity = struct()
        RestoringOwned = false
        SubflowEntry = false
    end
    
    properties (SetAccess=protected)
        LinearPolicy = struct()
        ImplicitStageSolver = []
    end
    methods
        function set.NonlinearTolerance(obj,value)
            obj.assertConfigurationIdle();obj.NonlinearTolerance=value;
        end
        function set.NonlinearMaxIterations(obj,value)
            obj.assertConfigurationIdle();obj.NonlinearMaxIterations=value;
        end
        function obj = ConstrainedIntegrator(nSteps, nStages, final)
            % ODEINTEGRATOR Constructor for ConstrainedIntegrator.
            %
            %   obj = ConstrainedIntegrator(nSteps, nStages, final) creates an ODE
            %   integrator with the specified parameters. This constructor
            %   is called by concrete subclasses to initialize the base
            %   class functionality.
            
            arguments
                nSteps (1, 1) double {mustBeInteger, mustBePositive, mustBeFinite}
                nStages (1, 1) double {mustBeInteger, mustBePositive, mustBeFinite}
                final (1, :) double {mustBeReal, mustBeFinite}
            end
            
            obj.NSteps = nSteps;
            obj.NStages = nStages;
            obj.Time = constructorTime(final);
            obj.initializeBaseWorkspace();
        end
        
        function [candidate,info]=applySubflow(obj,initial,start,h,options)
            %APPLYSUBFLOW Actual concrete formula without accepting a clock/history.
            arguments
                obj
                initial {mustBeNumeric,mustBeFinite,mustBeNonempty}
                start (1,1) double {mustBeReal,mustBeFinite}
                h (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
                options.L = []
                options.F = []
                options.S = []
                options.M = []
                options.P = []
                options.A = []
                options.B = []
                options.C = []
            end
            obj.assertNotSubflow();
            if obj.NSteps>1,error('mdemat:ode:UnsupportedSplitFactor','A multistep method cannot restart as a one-step flow.');end
            old=struct('U0',{obj.U0},'MLhs',obj.MLhs,'MRhs',{obj.MRhs},'Reports',{obj.SolveReports});
            obj.SubflowRunning=true;obj.SubflowEntry=true;guard=onCleanup(@()obj.restoreSubflow(old));
            stageGuard=obj.useStageTime(start);
            for i=1:obj.NStages,obj.U0{i,1}=initial;end
            options.dt=h;
            if isempty(options.P)&&isempty(options.A)&&isempty(options.B)&&isempty(options.C)
                options=rmfield(options,{'P','A','B','C'});
            end
            args=namedargs2cell(options);candidate=obj.step(args{:});
            if numel(candidate)~=numel(initial)||any(~isfinite(candidate),'all')
                error('mdemat:ode:InvalidEvolution','A subflow must retain finite coefficient axes.');
            end
            info=struct('Accepted',true,'InnerReport',struct('StageReports',{obj.SolveReports}));
            clear stageGuard guard
        end

        function obj = reset(obj)
            % RESET Reset the integrator to initial state.
            %
            %   obj = reset(obj) clears solution history, resets the
            %   timeline, and initializes storage arrays for left-hand side
            %   matrices and right-hand side vectors. The base constructor initializes its own storage directly;
            %   this public operation restarts an already constructed method.
            
            arguments
                obj mdemat.common.dae.structured.ConstrainedIntegrator
            end
            
            obj.assertNotSubflow();
            obj.initializeBaseWorkspace();
        end
        
        function obj = update(obj, U)
            % UPDATE Update the solution history with a new solution.
            %
            %   obj = update(obj, U) shifts the existing solution history
            %   and adds the new solution at the most recent position. For
            %   multi-step methods, this maintains the required number of
            %   previous solutions. For single-step methods, simply stores
            %   the current solution.
            
            arguments
                obj mdemat.common.dae.structured.ConstrainedIntegrator
                U {mustBeNumeric}
            end
            
            obj.assertNotSubflow();
            %< Shift history for multi-step methods
            if obj.NSteps > 1
                obj.U0 = circshift(obj.U0, [0, 1]);
            end
            
            %< Store new solution at all stage positions
            obj.add(U);
        end
        
        function obj = add(obj, U)
            % ADD Add a new solution at the newest position of history.
            %
            %   obj = add(obj, U) adds the new solution at the most recent
            %   position.
            
            arguments
                obj mdemat.common.dae.structured.ConstrainedIntegrator
                U {mustBeNumeric}
            end
            
            obj.assertNotSubflow();
            for i = 1:obj.NStages
                obj.U0{i, 1} = U;
            end
        end
        
        function obj = advance(obj)
            % ADVANCE Advance the timeline to the next time step.
            %
            %   obj = advance(obj) updates the timeline's internal time
            %   counter and step size information. Should be called after
            %   each successful integration step to maintain proper time
            %   synchronization.
            
            arguments
                obj mdemat.common.dae.structured.ConstrainedIntegrator
            end
            
            obj.assertNotSubflow();
            committed = mdemat.common.execution.commitTime(obj.Time);
            accepted = [obj.StepSize, obj.AcceptedStepSizes(1:end-1)];
            obj.Time = committed;
            obj.AcceptedStepSizes = accepted;
        end
        
        function obj = setTimeStep(obj, options)
            % SETTIMESTEP Set time step for the integrator timeline.
            %
            %   obj = setTimeStep(obj, h=h, C=C) sets time step as dt = C*h
            %   for dynamic timelines.
            %
            %   obj = setTimeStep(obj, h=h, C=C, p=p) sets time step as dt
            %   = C*h^p for dynamic timelines.
            %
            %   obj = setTimeStep(obj, dt=dt) directly sets the time step
            %   for manual control (use with caution).
            
            arguments
                obj mdemat.common.dae.structured.ConstrainedIntegrator
                options.dt (1, :) double {mustBeReal, mustBePositive, mustBeFinite} = []
                options.h (1, :) double {mustBeReal, mustBePositive, mustBeFinite} = []
                options.C (1, 1) double {mustBeReal, mustBePositive, mustBeFinite} = 1
                options.p (1, 1) double {mustBeReal, mustBePositive, mustBeFinite} = 1
            end
            
            obj.assertNotSubflow();
            if ~isempty(options.dt) && isempty(options.h) && isscalar(options.dt)
                step = options.dt;
            elseif isempty(options.dt) && isscalar(options.h)
                exponent = max(obj.NSteps/obj.Time.Count, options.p);
                step = options.C*options.h^exponent;
            else
                error('mdemat:common:ode:OdeIntegrator:InvalidInput', ...
                    'Specify exactly one scalar dt or h.');
            end
            obj.Time = mdemat.common.execution.prepareTime(obj.Time, step);
        end

        function step = get.StepSize(obj)
            step = obj.Time.Next-obj.Time.Now;
        end

        function finished = get.IsFinished(obj)
            finished = obj.Time.Now >= obj.Time.Final;
        end
    end

    methods (Sealed)
        function candidate=step(obj,varargin)
            %STEP Evaluate the actual formula without accepting a new clock.
            % The protected computeStep keeps each family's natural arguments;
            % this owner boundary alone handles failure rollback and validation.
            numericalGuard=obj.beginNumericalStep(); %#ok<NASGU>
            candidate=obj.computeStep(varargin{:});
            obj.acceptNumericalStep(candidate);
        end

        function configureCoefficients(obj,coefficients)
            %CONFIGURECOEFFICIENTS Validate a complete method coefficient set.
            % Representation/triangularity is checked, not order or stability.
            obj.assertNotSubflow();
            names={'alpha','beta','A','b','c','AI','AE','bI','bE'};
            names=names(cellfun(@(name)isprop(obj,name),names));
            if ~isstruct(coefficients)||~isscalar(coefficients)|| ...
                    ~isequal(sort(fieldnames(coefficients)),sort(names(:)))
                error('mdemat:ode:InvalidTableau','Provide exactly the coefficient fields owned by this method.');
            end
            for k=1:numel(names)
                value=coefficients.(names{k});
                if ~isfloat(value)||~isreal(value)||any(~isfinite(value),'all')
                    error('mdemat:ode:InvalidTableau','Method coefficients must be finite real floating values.');
                end
            end
            validateTableau(obj,coefficients);
            if isfield(coefficients,'alpha')&& ...
                    (~isrow(coefficients.alpha)||isempty(coefficients.alpha)||numel(coefficients.alpha)>obj.NSteps|| ...
                    ~isscalar(coefficients.beta)||coefficients.beta<=0)
                error('mdemat:ode:InvalidTableau','BDF coefficients must fit their history and have positive beta.');
            end
            obj.installMethodCoefficients(coefficients);
        end

        function bindStageSolvers(obj,main,augment)
            %BINDSTAGESOLVERS Explicit trusted runtime injection, only when idle.
            if nargin<3
                augment=[];if isprop(obj,'AugmentSolver'),augment=obj.AugmentSolver;end
            end
            obj.assertNotSubflow();
            obj.validateSolverBinding(main);
            if ~isequal(size(main),size(obj.Solver))
                error('mdemat:ode:InvalidSolverBinding','Main solver slots must retain the actual method stage layout.');
            end
            if isprop(obj,'AugmentSolver'),obj.validateSolverBinding(augment);
            elseif ~isempty(augment),error('mdemat:ode:InvalidSolverBinding','This method has no augmented stage solver.');end
            policyOwner=main;if iscell(policyOwner),policyOwner=policyOwner{1};end
            policy=obj.policyFor(policyOwner); % Complete fallible inspection before publication.
            obj.installAugmentSolver(augment);obj.Solver=main;obj.LinearPolicy=policy;
        end

        function installCompletedState(obj,history,massLhs,massRhs,time,accepted)
            %INSTALLCOMPLETEDSTATE Install fully validated numeric file state.
            % Local incomplete workspaces use capture/restoreWorkspace instead.
            obj.assertNotSubflow();mdemat.common.execution.validateTimeValue(time);
            if time.Next~=time.Now||~iscell(history)||~isequal(size(history),[obj.NStages,obj.NSteps])|| ...
                    ~finiteNumericTree(history)||~finiteNumericTree(massLhs)||~finiteNumericTree(massRhs)|| ...
                    ~isnumeric(accepted)||~isreal(accepted)||~isequal(size(accepted),[1,obj.NSteps])|| ...
                    any(~isfinite(accepted)|accepted<0)
                error('mdemat:ode:InvalidCheckpoint','Completed state has invalid time, numeric history or mass axes.');
            end
            needed=min(time.Count-1,obj.NSteps);shape=[];
            for column=1:obj.NSteps
                for row=1:obj.NStages
                    value=history{row,column};
                    if isempty(value)
                        if column<=needed,error('mdemat:ode:InvalidCheckpoint','A used method-history slot is missing.');end
                    elseif isempty(shape),shape=size(value);
                    elseif ~isequal(size(value),shape),error('mdemat:ode:InvalidCheckpoint','History coefficient axes disagree.');end
                end
            end
            if any(accepted(1:needed)<=0)||any(accepted(needed+1:end)~=0)
                error('mdemat:ode:InvalidCheckpoint','Accepted increments disagree with used history.');
            end
            obj.U0=history;obj.MLhs=massLhs;obj.MRhs=massRhs;
            obj.Time=time;obj.AcceptedStepSizes=accepted;
        end
    end

    methods (Hidden, Sealed)
        function validateCheckpointBoundary(obj)
            % The file codec may only inspect a quiescent completed endpoint.
            obj.assertNotSubflow();
            if obj.Time.Next~=obj.Time.Now
                error('mdemat:ode:InvalidCheckpoint','Capture only a completed boundary.');
            end
        end
        function workspace=captureWorkspace(obj)
            %CAPTUREWORKSPACE Trusted local rollback, including incomplete history.
            % This is not the persistent completed-step checkpoint grammar.
            % Borrowed callbacks/resources keep their references; their external
            % side effects are not owned or rolled back by this numerical owner.
            obj.assertNotSubflow();obj.RuntimeBusy=true;
            runtimeGuard=onCleanup(@()obj.endRuntimeWorkspace()); %#ok<NASGU>
            workspace=obj.captureOwnedWorkspace();
        end
        function restoreWorkspace(obj,workspace)
            %RESTOREWORKSPACE Restore this actual owner and its actual solvers.
            obj.assertNotSubflow();
            expected={'Format','Version','Owner','Class','Values','Method'};
            obj.requireRuntimeFields(workspace,expected);
            if ~isequal(workspace.Format,'mdemat.structuredRuntimeWorkspace')||~isequal(workspace.Version,1)|| ...
                    ~isa(workspace.Owner,'mdemat.common.dae.structured.ConstrainedIntegrator')|| ...
                    ~isscalar(workspace.Owner)||~isvalid(workspace.Owner)||workspace.Owner~=obj|| ...
                    ~strcmp(workspace.Class,class(obj))
                error('mdemat:ode:RuntimeWorkspace','Use the workspace of this exact temporal owner.');
            end
            value=workspace.Values;
            obj.requireRuntimeFields(value,{'Time','AcceptedStepSizes','U0','MLhs','MRhs', ...
                'NonlinearTolerance','NonlinearMaxIterations','SolveReports','LinearPolicy', ...
                'Solver','ImplicitStageSolver','EvaluationStart'});
            mdemat.common.execution.validateTimeValue(value.Time);
            if ~isnumeric(value.AcceptedStepSizes)||~isreal(value.AcceptedStepSizes)|| ...
                    ~isequal(size(value.AcceptedStepSizes),[1,obj.NSteps])|| ...
                    any(~isfinite(value.AcceptedStepSizes)|value.AcceptedStepSizes<0)|| ...
                    ~iscell(value.U0)||~iscell(value.SolveReports)|| ...
                    ~isstruct(value.LinearPolicy)||~isscalar(value.LinearPolicy)|| ...
                    ~isnumeric(value.NonlinearTolerance)||~isscalar(value.NonlinearTolerance)|| ...
                    ~isreal(value.NonlinearTolerance)||~isfinite(value.NonlinearTolerance)||value.NonlinearTolerance<=0|| ...
                    ~isnumeric(value.NonlinearMaxIterations)||~isscalar(value.NonlinearMaxIterations)|| ...
                    ~isreal(value.NonlinearMaxIterations)||~isfinite(value.NonlinearMaxIterations)|| ...
                    value.NonlinearMaxIterations<1||value.NonlinearMaxIterations~=fix(value.NonlinearMaxIterations)|| ...
                    ~(isempty(value.EvaluationStart)||(isnumeric(value.EvaluationStart)&&isscalar(value.EvaluationStart)&& ...
                    isreal(value.EvaluationStart)&&isfinite(value.EvaluationStart)))
                error('mdemat:ode:RuntimeWorkspace','Invalid declared temporal workspace values.');
            end
            % There is deliberately no used-history/file-checkpoint test here.
            before=obj.captureWorkspace();obj.RuntimeBusy=true;
            runtimeGuard=onCleanup(@()obj.endRuntimeWorkspace()); %#ok<NASGU>
            try
                obj.applyRuntimeWorkspace(workspace);
            catch failure
                obj.applyRuntimeWorkspace(before);rethrow(failure)
            end
        end
    end

    methods (Hidden)
        function record=snapshot(obj)
            obj.assertNotSubflow();
            record=mdemat.common.dae.structured.snapshotIntegrator(obj);
        end
        function obj=restore(obj,record)
            obj.assertNotSubflow();
            mdemat.common.dae.structured.restoreIntegrator(record,prototype=obj);
        end
        function policy=stagePolicy(obj,index)
            policy=obj.policyFor(obj.stageSolver(index));
        end
        function policy=policyFor(~,solver)
            if isstruct(solver)&&isfield(solver,'PendingPolicy')
                policy=solver.PendingPolicy;
            else
                policy=solver.settings();selection=solver.SelectionReport;
                if isfield(selection,'RequestedMethod')&&string(selection.RequestedMethod)=="auto"&& ...
                        isfield(selection,'SelectedClass')&&strcmp(selection.SelectedClass,class(solver))
                    policy.method="auto";
                end
            end
        end
        function adoptLinearPolicy(obj)
            obj.assertNotSubflow();
            % Keep the original selection policy independently of runtime factors.
            if iscell(obj.Solver),solver=obj.Solver{1};else,solver=obj.Solver;end
            obj.LinearPolicy=obj.policyFor(solver);
        end
        function restoreLinearPolicy(obj,policy)
            obj.assertNotSubflow();
            % Checkpoint rollback restores only validated plain configuration.
            obj.LinearPolicy=mdemat.common.linalg.linearSolverPolicy(policy);
        end
        function identity=methodIdentity(obj)
            identity=struct('Class',class(obj),'Version',1,'Parameters',obj.algorithmParameters());
        end
        function previous=setImplicitStageSolver(obj,solver)
            % Bind a concrete equation solver for a scoped physical subflow.
            obj.assertNotSubflow();
            previous=obj.ImplicitStageSolver;obj.ImplicitStageSolver=solver;
        end
        function guard = useStageTime(obj, start)
            %USESTAGETIME Scope callback evaluation without moving accepted Time.
            if obj.NumericalRunning||obj.RuntimeBusy
                error('mdemat:ode:RunInProgress','An active numerical operation cannot change its callback epoch.');
            end
            if ~isnumeric(start) || ~isscalar(start) || ~isreal(start) || ~isfinite(start) || ...
                    start < obj.Time.Now || start > obj.Time.Final
                error('mdemat:ode:InvalidStageTime', 'Subflow epoch lies outside the accepted interval.');
            end
            previous = obj.EvaluationStart;
            obj.EvaluationStart = start;
            guard = onCleanup(@() obj.restoreEvaluationStart(previous));
        end

        function restoreTime(obj, time, accepted)
            %RESTORETIME Restore validated value data, never a saved handle.
            %   Used by the explicit checkpoint grammar and internal startup.
            obj.assertNotSubflow();
            mdemat.common.execution.validateTimeValue(time);
            if ~isnumeric(accepted) || ~isreal(accepted) || ...
                    ~isequal(size(accepted), [1, obj.NSteps]) || ...
                    any(~isfinite(accepted) | accepted < 0)
                error('mdemat:ode:InvalidCheckpoint', 'Accepted step history has invalid axes or values.');
            end
            obj.Time = time;
            obj.AcceptedStepSizes = accepted;
        end
    end
    
    methods (Access=private)

        function validateSolverBinding(obj,value)
            if iscell(value)
                for k=1:numel(value),obj.validateSolverBinding(value{k});end
            elseif isempty(value)&&isnumeric(value)
                return
            elseif isa(value,'mdemat.common.linalg.LinearSolver')&&isscalar(value)&&isvalid(value)
                return
            elseif isstruct(value)&&isscalar(value)&&isfield(value,'PendingPolicy')
                mdemat.common.linalg.linearSolverPolicy(value.PendingPolicy);
            else
                error('mdemat:ode:InvalidSolverBinding','Use actual linear solvers or validated pending policies.');
            end
        end
        function guard=beginNumericalStep(obj)
            if obj.NumericalRunning||obj.RuntimeBusy||(obj.SubflowRunning&&~obj.SubflowEntry)
                error('mdemat:ode:RunInProgress','A numerical step cannot reenter its active owner.');
            end
            obj.SubflowEntry=false;obj.NumericalRunning=true;obj.NumericalAccepted=false;
            try
                obj.NumericalBefore=obj.captureOwnedWorkspace();obj.NumericalIdentity=obj.methodIdentity();
            catch failure
                obj.NumericalRunning=false;rethrow(failure)
            end
            guard=onCleanup(@()obj.endNumericalStep());
        end
        function acceptNumericalStep(obj,candidate)
            before=obj.NumericalBefore.Values;
            initial=before.U0{1};
            if ~isfloat(candidate)||~isequal(size(candidate),size(initial))|| ...
                    ~strcmp(class(candidate),class(initial))||any(~isfinite(candidate),'all')
                error('mdemat:ode:InvalidEvolution', ...
                    'A structured step preserves finite coefficient axes and precision; normalize initial data before solving.');
            end
            if ~isequaln(obj.Time,before.Time)||~isequaln(obj.AcceptedStepSizes,before.AcceptedStepSizes)|| ...
                    ~isequaln(obj.U0,before.U0)||~isequaln(obj.methodIdentity(),obj.NumericalIdentity)|| ...
                    ~isequaln(obj.NonlinearTolerance,before.NonlinearTolerance)|| ...
                    ~isequaln(obj.NonlinearMaxIterations,before.NonlinearMaxIterations)|| ...
                    ~isequaln(obj.LinearPolicy,before.LinearPolicy)
                error('mdemat:ode:AcceptedStateMutation','A mathematical stage cannot modify accepted history or the clock.');
            end
            obj.NumericalAccepted=true;
        end
        function initializeBaseWorkspace(obj)
            obj.U0 = cell(obj.NStages, obj.NSteps);
            obj.Time = mdemat.common.execution.timeData(obj.Time.Final, initial=obj.Time.Initial);
            obj.AcceptedStepSizes = zeros(1, obj.NSteps);
            obj.SolveReports = {};
            obj.EvaluationStart = [];
            
            %< Initialize mass term storage
            if obj.NStages > 1 && obj.NSteps == 1
                obj.MLhs = [];
                obj.MRhs = cell(obj.NStages+1, 1);
            elseif obj.NStages == 1 && obj.NSteps > 1
                obj.MLhs = [];
                obj.MRhs = cell(1, obj.NSteps);
            else
                obj.MLhs = [];
                obj.MRhs = [];
            end
        end
        function workspace=captureOwnedWorkspace(obj)
            values=struct('Time',obj.Time,'AcceptedStepSizes',obj.AcceptedStepSizes, ...
                'U0',{obj.U0},'MLhs',obj.MLhs,'MRhs',{obj.MRhs}, ...
                'NonlinearTolerance',obj.NonlinearTolerance,'NonlinearMaxIterations',obj.NonlinearMaxIterations, ...
                'SolveReports',{obj.SolveReports},'LinearPolicy',obj.LinearPolicy, ...
                'Solver',obj.captureSolverWorkspace(obj.Solver), ...
                'ImplicitStageSolver',obj.ImplicitStageSolver,'EvaluationStart',obj.EvaluationStart);
            workspace=struct('Format','mdemat.structuredRuntimeWorkspace','Version',1, ...
                'Owner',obj,'Class',class(obj),'Values',values,'Method',obj.captureMethodWorkspace());
        end
        function endNumericalStep(obj)
            cleanup=onCleanup(@()obj.clearNumericalStep()); %#ok<NASGU>
            if ~obj.NumericalAccepted,obj.applyRuntimeWorkspace(obj.NumericalBefore);end
        end
        function clearNumericalStep(obj)
            obj.NumericalBefore=[];obj.NumericalIdentity=struct();obj.NumericalRunning=false;obj.NumericalAccepted=false;
        end
        function endOwnedRestore(obj),obj.RestoringOwned=false;end
        function endRuntimeWorkspace(obj),obj.RuntimeBusy=false;end
        function applyRuntimeWorkspace(obj,workspace)
            obj.RestoringOwned=true;restoreGuard=onCleanup(@()obj.endOwnedRestore()); %#ok<NASGU>
            value=workspace.Values;obj.restoreMethodWorkspace(workspace.Method);
            obj.Solver=obj.restoreSolverWorkspace(value.Solver);
            obj.Time=value.Time;obj.AcceptedStepSizes=value.AcceptedStepSizes;
            obj.U0=value.U0;obj.MLhs=value.MLhs;obj.MRhs=value.MRhs;
            obj.NonlinearTolerance=value.NonlinearTolerance;obj.NonlinearMaxIterations=value.NonlinearMaxIterations;
            obj.SolveReports=value.SolveReports;obj.LinearPolicy=value.LinearPolicy;
            % This declared slot is a value or a borrowed callback owner; do
            % not inspect arbitrary application objects or copy their resources.
            obj.ImplicitStageSolver=value.ImplicitStageSolver;
            obj.EvaluationStart=value.EvaluationStart;
        end
    end

    methods (Access = protected)

        function installMethodCoefficients(~,coefficients)
            if ~isempty(fieldnames(coefficients)),error('mdemat:ode:InvalidTableau','This method has no configurable coefficients.');end
        end
        function installAugmentSolver(~,~)
            % BE/FE/BDF use their main stage solver for augmented systems.
        end
        function workspace=captureMethodWorkspace(~),workspace=struct();end
        function restoreMethodWorkspace(obj,workspace)
            obj.requireRuntimeFields(workspace,{});
        end
        function saved=captureSolverWorkspace(~,solver)
            saved=captureLinearRuntime(solver);
        end
        function solver=restoreSolverWorkspace(~,saved)
            solver=restoreLinearRuntime(saved);
        end
        function requireRuntimeFields(~,record,names)
            if ~isstruct(record)||~isscalar(record)|| ...
                    ~isequal(sort(fieldnames(record)),sort(reshape(names,[],1)))
                error('mdemat:ode:RuntimeWorkspace','The declared runtime workspace fields are incomplete.');
            end
        end
        function restoreSubflow(obj,old)
            obj.U0=old.U0;obj.MLhs=old.MLhs;obj.MRhs=old.MRhs;
            obj.SolveReports=old.Reports;obj.SubflowRunning=false;obj.SubflowEntry=false;
        end
        function assertNotSubflow(obj)
            if obj.SubflowRunning||obj.RuntimeBusy||obj.NumericalRunning
                error('mdemat:ode:RunInProgress','An active numerical operation cannot reenter or mutate its accepted owner.');
            end
        end
        function parameters=algorithmParameters(obj)
            parameters=struct();
            for name=["A","b","c","AI","AE","bI","bE","Startup"]
                if isprop(obj,name),parameters.(name)=obj.(name);end
            end
        end
    end
    methods (Sealed,Access=protected)
        function assertConfigurationIdle(obj)
            if ~obj.RestoringOwned,obj.assertNotSubflow();end
        end
        function resetSolvers(obj,count,policy)
            obj.LinearPolicy=mdemat.common.linalg.linearSolverPolicy(policy);
            pending=struct('PendingPolicy',obj.LinearPolicy,'Lhs',[],'Rhs',[],'LhsHash',[],'IsPrecomputed',false);
            if count==0,obj.Solver=pending;
            else,obj.Solver=repmat({pending},1,count);end
            % Single-stage BE/FE/BDF use only the main solver. Avoid a
            % virtual augmentation hook while their leaf is constructing.
            if count>0,obj.installAugmentSolver(pending);end
        end
    end
    methods (Access=protected)
        function solver=stageSolver(obj,index)
            if index==0,solver=obj.Solver;else,solver=obj.Solver{index};end
        end
        function prepareStageMatrix(obj,index,A)
            solver=obj.stageSolver(index);policy=obj.stagePolicy(index);rhs=solver.Rhs;
            if isstruct(solver)
                solver=mdemat.common.linalg.createLinearSolver(A,policy);
            else
                changed=isempty(solver.Lhs)||~strcmp(class(solver.Lhs),class(A))|| ...
                    issparse(solver.Lhs)~=issparse(A)||isreal(solver.Lhs)~=isreal(A)||~isequal(solver.Lhs,A);
                if changed&&policy.method=="auto"
                    solver=mdemat.common.linalg.createLinearSolver(A,policy);
                else,solver.setLhs(A);end
            end
            solver.setRhs(rhs);
            if index==0,obj.Solver=solver;else,obj.Solver{index}=solver;end
        end
        function setStageRhs(obj,index,rhs)
            solver=obj.stageSolver(index);
            if isstruct(solver),solver.Rhs=rhs;else,solver.setRhs(rhs);end
            if index==0,obj.Solver=solver;else,obj.Solver{index}=solver;end
        end
        function prepareAugmentMatrix(obj,A)
            solver=obj.AugmentSolver;rhs=solver.Rhs;policy=obj.policyFor(solver);
            if isstruct(solver),solver=mdemat.common.linalg.createLinearSolver(A,policy);
            elseif policy.method=="auto"&&~isequal(solver.Lhs,A),solver=mdemat.common.linalg.createLinearSolver(A,policy);
            else,solver.setLhs(A);end
            solver.setRhs(rhs);obj.installAugmentSolver(solver);
        end

        function time = evaluationTime(obj)
            if isempty(obj.EvaluationStart), time = obj.Time.Now;
            else, time = obj.EvaluationStart;
            end
        end

        function step = effectiveStep(obj, override)
            %EFFECTIVESTEP Validate a formula substep without moving clocks.
            if isempty(override), step = obj.StepSize; else, step = override; end
            start = obj.evaluationTime();
            if ~isnumeric(step) || ~isscalar(step) || ~isreal(step) || ...
                    ~isfinite(step) || step <= 0 || start >= obj.Time.Final || ...
                    (isempty(obj.EvaluationStart) && start+step <= start) || ...
                    start+step > obj.Time.Final
                error('mdemat:ode:InvalidStepSize', ...
                    'A numerical step requires a finite positive representable increment within the interval.');
            end
        end

        function matrix = assembleAugmentedMatrix(~, blocks)
            %ASSEMBLEAUGMENTEDMATRIX Retain the differential operator's sparse strategy.
            %   Algebraic rows/columns may be supplied as ordinary full vectors. Their
            %   representation does not turn a sparse differential stage into a dense
            %   global system. The generic block helper counts entries and checks its
            %   temporary-storage budget before constructing any global sparse matrix;
            %   a genuinely dense physical core retains the existing automatic strategy.
            if issparse(blocks{1,1})
                matrix = mdemat.common.linalg.block(blocks,Storage="sparse");
            else
                matrix = mdemat.common.linalg.block(blocks);
            end
        end

        function [left, right, prescribed] = constraintData(obj, A, B, C, state, time)
            %CONSTRAINTDATA Evaluate a constraint in its current state/time.
            left = obj.evalOp(A, state, time);
            right = obj.evalOp(B, state, time);
            prescribed = obj.evalOp(C, state, time);
            if isempty(prescribed) && (~isempty(left) || ~isempty(right))
                prescribed = zeros(max(size(left, 1), size(right, 1)), 1, 'like', state);
            end
        end

        function state = recoverMultipliers(obj, physical, A, B, C, time)
            %RECOVERMULTIPLIERS Enforce A(u,lambda)u+B(u,lambda)lambda=C.
            %   Final recovery uses the same callback convention as stages.
            %   B must be solvable for this RK algebraic-recovery formulation.
            previous = obj.U0{1};
            guess = previous(numel(physical)+1:end);
            context = [physical; guess];
            [left, right, prescribed] = obj.constraintData(A, B, C, context, time);
            rhs = prescribed;
            if ~isempty(left), rhs = rhs-left*physical; end
            if isa(A, 'function_handle') || isa(B, 'function_handle') || isa(C, 'function_handle')
                residual = @(candidate) obj.multiplierResidual(physical, candidate, A, B, C, time);
                multiplier = obj.solveImplicitStage(residual, guess);
            else
                obj.prepareAugmentMatrix(right);
                obj.AugmentSolver.setRhs(rhs);
                multiplier = obj.AugmentSolver.solve();
            end
            state = [physical; multiplier];
        end

        function [residual, scale] = multiplierResidual(obj, physical, multiplier, A, B, C, time)
            [left, right, prescribed] = obj.constraintData(A, B, C, [physical; multiplier], time);
            rightTerm = right*multiplier;
            residual = rightTerm-prescribed;
            leftTerm = [];
            if ~isempty(left)
                leftTerm = left*physical;
                residual = residual+leftTerm;
            end
            if nargout > 1
                scale = equationRowScale(numel(residual), ...
                    {leftTerm,rightTerm,prescribed}, {left,right});
            end
        end

        function mass = completeConstraintMass(obj, mass, P, A, B, C)
            % COMPLETECONSTRAINTMASS Identity applies to differential DOFs,
            % not to the packed algebraic multipliers appended to history.
            if ~isempty(mass) || (isempty(P) && isempty(A) && isempty(B) && isempty(C))
                return;
            end
            state = obj.U0{1};
            time = obj.evaluationTime();
            if ~isempty(A)
                matrix = obj.evalOp(A, state, time);
                count = size(matrix, 2);
            elseif ~isempty(P)
                matrix = obj.evalOp(P, state, time);
                count = size(matrix, 1);
            elseif ~isempty(B)
                matrix = obj.evalOp(B, state, time);
                count = numel(state)-size(matrix, 2);
            else
                prescribed = obj.evalOp(C, state, time);
                count = numel(state)-numel(prescribed);
            end
            if count < 1 || count > numel(state)
                error('mdemat:ode:InvalidConstraintShape', 'Differential and algebraic axes are inconsistent.');
            end
            mass = speye(count);
        end

        function validateTransferCoupling(obj, M, L, F, S, P)
            %VALIDATETRANSFERCOUPLING Validate declarations and certified flows.
            % Numeric zero slopes and algebraic recovery without feedback are
            % allowed. A callback is not assumed identically zero by sampling.
            % This shared step boundary must reject empty struct declarations
            % before individual formulas can treat isempty(S) as an omitted term.
            % Validation never evaluates a coefficient at an extra time/state.
            terms = {L, F, S, P};
            for index = 1:numel(terms)
                if isstruct(terms{index}), validateTimeFunctionDeclaration(terms{index}); end
            end
            if isstruct(M)
                validateTransportActions(M);
                M.Validate(obj,terms);
            elseif isa(M,'function_handle') && nargin(M)==2
                error('mdemat:dae:AmbiguousTwoTimeMass', ...
                    'A two-time transport is not a mass callback; declare it with custom.sldg.transferEquation.');
            end
        end

        function [residual, scale] = implicitResidual(obj, state, mass, base, factor, L, F, S, P, A, B, C, time)
            % IMPLICITRESIDUAL Preserve the already assembled history/transfer
            % mass while evaluating current-stage physics at the candidate.
            count = size(mass, 1);
            physical = state(1:count);
            slope = zeros(count, 1, 'like', state);
            linear = obj.evalOp(L, state, time);
            linearTerm = [];
            if ~isempty(linear)
                linearTerm = linear*physical;
                slope = slope+linearTerm;
            end
            nonlinear = obj.evalOp(F, state, time);
            if ~isempty(nonlinear), slope = slope+nonlinear; end
            source = obj.evalOp(S, state, time);
            if ~isempty(source), slope = slope+source; end
            coupling = obj.evalOp(P, state, time);
            couplingTerm = [];
            if ~isempty(coupling)
                couplingTerm = coupling*state(count+1:end);
                slope = slope+couplingTerm;
            end
            massTerm = mass*physical;
            residual = massTerm-base-factor*slope;
            if nargout > 1
                scale = equationRowScale(count, ...
                    {massTerm,base,factor*linearTerm,factor*nonlinear, ...
                     factor*source,factor*couplingTerm}, ...
                    {mass,linear,coupling},[1,abs(factor),abs(factor)]);
            end
            if numel(state) > count
                [lhs, rhs, prescribed] = obj.constraintData(A, B, C, state, time);
                constraint = -prescribed;
                leftTerm = []; rightTerm = [];
                if ~isempty(lhs)
                    leftTerm = lhs*physical;
                    constraint = constraint+leftTerm;
                end
                if ~isempty(rhs)
                    rightTerm = rhs*state(count+1:end);
                    constraint = constraint+rightTerm;
                end
                residual = [residual; constraint];
                if nargout > 1
                    scale = [scale;equationRowScale(numel(constraint), ...
                        {leftTerm,rightTerm,prescribed},{lhs,rhs})];
                end
            end
        end

        function state = solveImplicitStage(obj, residual, guess, equation)
            %SOLVEIMPLICITSTAGE Freeze row units before every acceptance gate.
            % The initial residual returns its already evaluated term scales;
            % no extra coefficient/time callback is needed to build the metric.
            if nargin<4,equation=[];end
            [initialResidual,scale] = residual(guess);
            unscaledRows = scale == 0;
            scale(unscaledRows) = 1;
            if ~isreal(scale) || any(~isfinite(scale) | scale <= 0) || ...
                    ~isequal(size(scale),size(initialResidual))
                error('mdemat:ode:NonlinearStageFailed', ...
                    'The initial stage does not define finite positive equation-row scales.');
            end
            % Report the physical ResidualNorm/Tolerance pair.
            % Actual acceptance uses the same dimensionless metric as Newton.
            tolerance = obj.NonlinearTolerance*max(scale);
            if ~isfinite(tolerance)
                error('mdemat:ode:NonlinearStageFailed', 'The scaled implicit residual tolerance must be finite.');
            end
            initialNorm = norm(initialResidual);
            initialScaledNorm = norm(initialResidual./scale);
            if ~isfinite(initialScaledNorm)
                error('mdemat:ode:NonlinearStageFailed', 'The initial implicit residual must be finite.');
            end
            iterations = 0;
            state = guess;
            statistics = struct('nlIter', 0, 'fNorm', initialNorm, ...
                'xNorm', 0, 'convergedId', 1, ...
                'convergedMessage', 'Initial residual satisfies tolerance', ...
                'krylovStats', struct('exitStatusId', zeros(0, 1), ...
                    'linearRes', zeros(0, 1), 'linearSteps', zeros(0, 1), ...
                    'rawIterations', {cell(0, 1)}, ...
                    'resVec', {cell(0, 1)}));
            if initialScaledNorm > obj.NonlinearTolerance
                if ~isempty(obj.ImplicitStageSolver)&&~isempty(equation)
                    [state,statistics]=obj.ImplicitStageSolver.solve(residual,guess,equation);
                else
                    controls=struct('fTol',obj.NonlinearTolerance,'residualScale',scale,'xTol',eps(class(guess)), ...
                        'maxIter',obj.NonlinearMaxIterations,'differenceScheme','central4');
                    if ~isreal(guess)||~isreal(initialResidual)
                        [realResidual,x0,unpack,realScale]=mdemat.common.optimize.realifyResidual(residual,guess(:),scale);
                        controls.residualScale=realScale;controls.derivativeDomain='realified';
                        solver=mdemat.common.optimize.NewtonKrylovSolver(controls);
                        [x,statistics]=solver.solve(realResidual,x0);state=unpack(x);statistics.Realified=true;
                    else
                        controls.derivativeDomain='real';solver=mdemat.common.optimize.NewtonKrylovSolver(controls);
                        [state,statistics]=solver.solve(residual,guess);
                    end
                end
                iterations=statistics.nlIter;
            end
            finalResidual = residual(state);
            finalNorm = norm(finalResidual);
            scaledNorm = norm(finalResidual./scale);
            % Initially zero rows have no inferred unit. They may remain exact
            % zero; an activated row cannot be accepted using an arbitrary 1.
            converged = all(isfinite(state), 'all') && isfinite(scaledNorm) && ...
                scaledNorm <= obj.NonlinearTolerance && all(finalResidual(unscaledRows) == 0);
            obj.SolveReports{end+1} = struct('Converged', converged, ...
                'ResidualNorm', finalNorm, 'Tolerance', tolerance, 'Iterations', iterations, ...
                'ScaledResidualNorm',scaledNorm,'ScaledTolerance',obj.NonlinearTolerance, ...
                'ResidualScale',scale,'InitiallyUnscaledRows',unscaledRows, ...
                'NonlinearStatistics', statistics);
            if ~converged
                error('mdemat:ode:NonlinearStageFailed', ...
                    'Implicit stage residual %g exceeds tolerance %g after %d iterations.', ...
                    finalNorm, tolerance, iterations);
            end
        end

        function Me = evalMLhs(obj, M, t)
            % EVALMLhS Evaluate mass operator for left-hand side.
            %
            %   Me = evalMLhs(obj, M, t) evaluates the mass operator
            %   for use in the left-hand side matrix construction. Handles
            %   empty, constant, and time-dependent mass operators.
            
            assert(all(isscalar(t), 'all'), 'mdemat:common:ode:OdeIntegrator:InvalidInput', ...
                '%s', 'Lhs mass requires a scalar time.');
            
            if isempty(M)
                Me = speye(length(obj.U0{1}));
            elseif isstruct(M)
                validateTransportActions(M);
                obj.MLhs=M.Mass(t);Me=obj.MLhs;
            elseif isa(M, 'function_handle')
                switch nargin(M)
                    case 1
                        obj.MLhs = M(t);
                    case 2
                        error('mdemat:dae:AmbiguousTwoTimeMass','Declare transport with its explicit SL owner.');
                    otherwise
                        assert(all(0, 'all'), 'mdemat:common:ode:OdeIntegrator:InvalidInput', ...
                            '%s', 'Mass function requires 1 or 2 arguments.');
                end
                Me = obj.MLhs;
            else
                Me = M;
            end
        end
        
        function Me = evalMRhs(obj, i, M, t)
            % EVALMRhS Evaluate mass operator for right-hand side.
            %
            %   Me = evalMRhs(obj, i, M, t) evaluates the mass
            %   operator for use in right-hand side vector construction.
            %   Handles caching for efficiency.
            %   An explicit transferred-equation record supplies Mass(tTo)
            %   for the left mass and History(tTo,tFrom) as one cell
            %   {lift,transfer}; transported history is transfer*uOld+lift.
            
            if isempty(M)
                Me = [];
            elseif isstruct(M)
                validateTransportActions(M);
                if numel(t)<2,error('mdemat:dae:MissingTransportEpoch','Transport requires both endpoint epochs.');end
                Me=M.History(t(1),t(2));
                if ~iscell(Me)||numel(Me)~=2,error('mdemat:dae:InvalidTransportHistory','A declared history action returns its two numerical contributions.');end
                obj.setMRhs(i,Me{2});
            elseif isa(M, 'function_handle')
                switch nargin(M)
                    case 1
                        if isscalar(t)
                            te = t;
                        else
                            te = t(2);
                        end
                        % A time callback may change at constant step size.
                        Me = M(te);
                        obj.setMRhs(i, Me);
                    case 2
                        error('mdemat:dae:AmbiguousTwoTimeMass','Declare transport with its explicit SL owner.');
                    otherwise
                        assert(all(0, 'all'), 'mdemat:common:ode:OdeIntegrator:InvalidInput', ...
                            '%s', 'Mass function requires 1 or 2 arguments.');
                end
            else
                Me = M;
            end
        end
        
        function Oe = evalOp(~, O, U, t)
            % EVALOP Evaluate a general operator (L, F, or S).
            %
            %   Oe = evalOp(obj, O, U, t) evaluates linear,
            %   nonlinear, or source operators with flexible argument
            %   handling. struct('timeFunction',@(t) ...) explicitly declares
            %   state independence and evaluates at the current stage t(1).
            %   Ordinary function handles retain the state callback protocol.
            
            if isstruct(O)
                validateTimeFunctionDeclaration(O);
                Oe = O.timeFunction(t(1));
                if ~(isnumeric(Oe) || islogical(Oe)) || isempty(Oe) || ~allfinite(Oe)
                    error('mdemat:ode:InvalidTimeFunctionValue', ...
                        'A time coefficient must return nonempty finite numeric values; omit a zero term with [].');
                end
            elseif isempty(O)
                Oe = [];
            elseif isa(O, 'function_handle')
                switch nargin(O)
                    case 1
                        Oe = O(U);
                    case 2
                        if isscalar(t)
                            te = t;
                        else
                            te = t(1);
                        end
                        Oe = O(U, te);
                    case 3
                        assert(all(length(t) >= 2, 'all'), 'mdemat:common:ode:OdeIntegrator:InvalidInput', ...
                            '%s', 'Operator function requires at least 2 time values.');
                        Oe = O(U, t(1), t(2));
                    otherwise
                        assert(all(0, 'all'), 'mdemat:common:ode:OdeIntegrator:InvalidInput', ...
                            '%s', 'Operator function requires 1, 2 or 3 arguments.');
                end
            else
                Oe = O;
            end
        end
        
        function obj = setMRhs(obj, i, M)
            % SETMRhS Update the Rhs mass operator cache.
            %
            %   obj = setMRhs(obj, i, M) stores the evaluated Rhs mass
            %   operator in the appropriate cache location.
            
            if isempty(i)
                obj.MRhs = M;
            else
                obj.MRhs{i} = M;
            end
        end
        
    end
    
    methods (Abstract,Access=protected)
        % Actual formula, enclosed by the sealed public step transaction.
        U = computeStep(obj, varargin)
    end

    methods (Access = private)
        function restoreEvaluationStart(obj, previous)
            obj.EvaluationStart = previous;
        end
    end
end

function validateTimeFunctionDeclaration(operator)
if ~isscalar(operator) || ~isequal(fieldnames(operator),{'timeFunction'}) || ...
        ~isa(operator.timeFunction,'function_handle') || ~isscalar(operator.timeFunction)
    error('mdemat:ode:InvalidTimeFunction', ...
        'An explicit time coefficient is a scalar struct with only one scalar timeFunction handle.');
end
end

function scale = equationRowScale(count,terms,matrices,multipliers)
%EQUATIONROWSCALE Initial row units, homogeneous in real equation-unit changes.
%   Actual term magnitudes give a relative reference; coefficient row maxima
%   supply the default unit-state reference when an initial component is zero.
%   There is deliberately no unit-one floor on a nonzero equation. All terms
%   have already been evaluated at the prescribed stage/time. Only row vectors
%   are made full; a sparse physical matrix is never expanded.
scale = zeros(count,1);
if nargin < 4, multipliers = ones(1,numel(matrices)); end
for index = 1:numel(terms)
    value = terms{index};
    if isempty(value), continue; end
    % A finite complex value can have an unrepresentable Euclidean magnitude.
    % Component magnitudes define an equivalent finite reference in that case.
    magnitude = max(abs(real(value)),abs(imag(value)));
    if isscalar(magnitude), magnitude = repmat(magnitude,count,1); end
    if ~isequal(size(magnitude),[count,1])
        error('mdemat:ode:NonlinearStageFailed','Residual terms must have one entry per equation.');
    end
    scale = max(scale,double(magnitude));
end
for index = 1:numel(matrices)
    value = matrices{index};
    if isempty(value), continue; end
    if isscalar(value)
        bound = repmat(max(abs(real(value)),abs(imag(value))),count,1);
    elseif size(value,1) ~= count
        error('mdemat:ode:NonlinearStageFailed','Coefficient rows must match the stage equations.');
    else
        bound = full(max(max(abs(real(value)),abs(imag(value))),[],2));
    end
    scale = max(scale,multipliers(index)*double(bound));
end
end

function validateTransportActions(value)
if ~isscalar(value)||~isequal(sort(fieldnames(value)),sort({'Type';'Mass';'History';'Validate'}))|| ...
        ~isequal(value.Type,"mdemat.transferredEquation")||~isa(value.Mass,'function_handle')|| ...
        ~isa(value.History,'function_handle')||~isa(value.Validate,'function_handle')
    error('mdemat:dae:InvalidStageActions','Use an explicitly declared stage mass/history action record.');
end
end

function saved=captureLinearRuntime(solver)
if iscell(solver)
    values=cellfun(@captureLinearRuntime,solver,UniformOutput=false);
    saved=struct('Kind','cell','Value',{values});
elseif isa(solver,'mdemat.common.linalg.LinearSolver')&&isscalar(solver)
    saved=struct('Kind','method','Owner',solver,'Workspace',solver.captureWorkspace());
elseif isstruct(solver)&&isscalar(solver)&&isfield(solver,'PendingPolicy')
    saved=struct('Kind','pending','Value',solver);
elseif isnumeric(solver)&&isempty(solver)
    saved=struct('Kind','empty','Value',solver);
else
    error('mdemat:ode:RuntimeWorkspace','A stage solver must be an actual linear owner or its pending policy.');
end
end
function solver=restoreLinearRuntime(saved)
if ~isstruct(saved)||~isscalar(saved)||~isfield(saved,'Kind')
    error('mdemat:ode:RuntimeWorkspace','Invalid stage-solver workspace.');
end
switch saved.Kind
    case 'cell'
        if ~isfield(saved,'Value')||~iscell(saved.Value),error('mdemat:ode:RuntimeWorkspace','Invalid stage solver cells.');end
        solver=cellfun(@restoreLinearRuntime,saved.Value,UniformOutput=false);
    case 'method'
        if ~all(isfield(saved,{'Owner','Workspace'}))|| ...
                ~isa(saved.Owner,'mdemat.common.linalg.LinearSolver')||~isscalar(saved.Owner)||~isvalid(saved.Owner)
            error('mdemat:ode:RuntimeWorkspace','Invalid actual stage solver owner.');
        end
        saved.Owner.restoreWorkspace(saved.Workspace);solver=saved.Owner;
    case 'pending'
        if ~isfield(saved,'Value')||~isstruct(saved.Value)||~isscalar(saved.Value)||~isfield(saved.Value,'PendingPolicy')
            error('mdemat:ode:RuntimeWorkspace','Invalid pending stage solver policy.');
        end
        solver=saved.Value;
    case 'empty'
        if ~isfield(saved,'Value')||~isnumeric(saved.Value)||~isempty(saved.Value),error('mdemat:ode:RuntimeWorkspace','Invalid empty stage solver.');end
        solver=saved.Value;
    otherwise
        error('mdemat:ode:RuntimeWorkspace','Unknown stage solver workspace kind.');
end
end

function valid=finiteNumericTree(value)
if isnumeric(value),valid=all(isfinite(value),'all');
elseif iscell(value),valid=all(cellfun(@finiteNumericTree,value),'all');
else,valid=false;end
end
