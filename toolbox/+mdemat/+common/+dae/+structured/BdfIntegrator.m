classdef BdfIntegrator < mdemat.common.dae.structured.ConstrainedIntegrator
    % BDFINTEGRATOR Backward Differentiation Formula integrator base class.
    %
    %   BdfIntegrator implements multi-step Backward Differentiation
    %   Formula (BDF) methods for solving ordinary differential equations
    %   of the form:
    %
    %   \f[
    %     \frac{\mathrm{d}(Mu)}{\mathrm{d}t} = Lu + F(u,t) + S,
    %   \f]
    %
    %   where \f$M\f$ is a mass operator, \f$L\f$ is a linear operator, and
    %   \f$S\f$ is a source term. BDF methods use multiple previous time
    %   steps to achieve higher-order accuracy. BDF2 is A-stable; higher
    %   orders have more restricted stability regions.
    %
    %   BDF methods solve the current nonlinear stage implicitly, with an
    %   independently checked JFNK residual. They are useful for stiff ODEs where
    %   explicit methods would require prohibitively small time steps.
    %
    %   The integrator also supports augmented systems with constraints by
    %   providing coupling operators (P), constraint matrices (A, B), and
    %   constraint source terms (C). When constraint parameters are provided,
    %   the integrator automatically switches to augmented mode.
    %
    % See also:
    %   mdemat.common.dae.structured.ConstrainedIntegrator, mdemat.common.dae.structured.Bdf2Integrator,
    %   mdemat.common.dae.structured.BeIntegrator

    properties (SetAccess=protected)
        alpha % Coefficients for previous solution values (row vector)
        beta  % Coefficient for current derivative evaluation (scalar)
    end

    methods
        function obj = BdfIntegrator(nSteps, final)
            % BDFINTEGRATOR Constructor for BdfIntegrator.
            %
            %   obj = BdfIntegrator(nSteps, final) creates a BDF integrator
            %   with the specified number of time steps and final time.

            arguments
                nSteps {mustBeInteger, mustBePositive}
                final {mustBeNumeric}
            end

            obj@mdemat.common.dae.structured.ConstrainedIntegrator(nSteps, 1, final);
            obj.resetSolvers(0,struct());
        end

        function obj = reset(obj, options)
            % RESET Reset the BDF integrator to initial state.
            %
            %   obj = reset(obj) calls the parent reset method and resets
            %   the underlying linear solver.

            arguments
                obj mdemat.common.dae.structured.BdfIntegrator
                options.linOpts struct = struct() % Linear solver options
            end

            reset@mdemat.common.dae.structured.ConstrainedIntegrator(obj);

            obj.resetSolvers(0,options.linOpts);
        end

        function obj = setTimeStep(obj, options)
            % SETTIMESTEP Set time step and coefficients for the BDF
            % integrator.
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
                obj mdemat.common.dae.structured.BdfIntegrator
                options.dt {mustBeNumeric, mustBePositive} = []
                options.h {mustBeNumeric, mustBePositive} = []
                options.C {mustBeNumeric, mustBePositive} = 1
                options.p {mustBeNumeric, mustBePositive} = 1
            end

            varargin = namedargs2cell(options);
            setTimeStep@mdemat.common.dae.structured.ConstrainedIntegrator(obj, varargin{:});
            obj.setCoefficients();
        end

    end

    methods (Access=protected)
        function U = computeStep(obj, options)
            % STEP Advance one time step using the BDF method.
            %
            %   U = step(obj, L=L, S=S, M=M) performs a complete time step by
            %   solving the implicit BDF system. For BDF methods, this
            %   is equivalent to computing a single stage.
            %
            %   U = step(obj, L=L, S=S, M=M, P=P, A=A, B=B, C=C) performs a
            %   complete time step for augmented BDF systems with constraints.

            arguments
                obj mdemat.common.dae.structured.BdfIntegrator
                options.L = [] % Linear operator
                options.F = [] % Nonlinear current-state term (implicit)
                options.S = [] % Source term
                options.M = [] % Mass operator
                options.P = [] % Coupling operator (triggers augmented mode)
                options.A = [] % Constraint matrix (triggers augmented mode)
                options.B = [] % Constraint coupling matrix
                options.C = [] % Constraint source term
                options.dt = [] % Time step override
                options.fn = [] % Custom step function
            end

            if ~isempty(options.fn)
                U = options.fn(obj, options);
                return;
            end

            obj.SolveReports = {};
            obj.validateTransferCoupling(options.M, options.L, options.F, options.S, options.P);
            options.M = obj.completeConstraintMass(options.M, options.P, options.A, options.B, options.C);

            dt = obj.effectiveStep(options.dt);
            obj.setCoefficients(dt);

            U = obj.stage(options.L, options.F, options.S, options.M, ...
                options.P, options.A, options.B, options.C, dt);
        end
    end

    methods (Access = protected)
        function obj = setLhs(obj, L, M, P, A, B, dt, t)
            % SETLhs Set the left-hand side matrix for the BDF system.

            %< Detect augmented mode
            isAugmented = ~isempty(P) || ~isempty(A) || ~isempty(B);

            %< Evaluate mass operator for LHS
            Me = obj.evalMLhs(M, t);

            %< Evaluate linear operator if provided
            if ~isempty(L)
                Le = obj.evalOp(L, [], t);
            else
                Le = [];
            end

            if isAugmented
                %< Construct augmented block matrix
                Lhs = cell(2, 2);

                %< Block (1,1): M - dt*beta*L
                Lhs{1, 1} = Me;
                if ~isempty(Le)
                    Lhs{1, 1} = Lhs{1, 1} - dt * obj.beta * Le;
                end

                %< Block (1,2): -dt*beta*P
                if ~isempty(P)
                    Pe = obj.evalOp(P, [], t);
                    Lhs{1, 2} = -dt * obj.beta * Pe;
                else
                    Lhs{1, 2} = [];
                end

                %< Block (2,1): A
                Lhs{2, 1} = A;

                %< Block (2,2): B
                Lhs{2, 2} = B;

                Lhs = obj.assembleAugmentedMatrix(Lhs);
            else
                %< Regular: M - dt*beta*L
                Lhs = Me;
                if ~isempty(Le)
                    Lhs = Lhs - dt * obj.beta * Le;
                end
            end

            obj.prepareStageMatrix(0,Lhs);
            obj.Solver.precompute();
        end

        function obj = setRhs(obj, S, M, C, dt, ~)
            % SETRhs Set the right-hand side vector for the BDF system.

            %< Detect augmented mode
            isAugmented = ~isempty(C);

            m = min(obj.Time.Count, obj.NSteps);

            %< Initialize with mass term contribution from previous solutions
            Rhs1 = 0;
            for j = 1:m
                if isempty(M)
                    R = obj.U0{j};
                elseif iscell(M)
                    entry = M{j};
                    if iscell(entry)
                        n = size(entry{2}, 2);
                        R = entry{2} * obj.U0{j}(1:n);
                        if ~isempty(entry{1}), R = R+entry{1}(1:n); end
                    elseif isempty(entry)
                        R = obj.U0{j};
                    else
                        n = size(entry, 2);
                        R = entry*obj.U0{j}(1:n);
                    end
                else
                    n = size(M, 2);
                    R = M * obj.U0{j}(1:n);
                end
                Rhs1 = Rhs1 - obj.alpha(j) * R;
            end

            %< Add source term contribution
            if ~isempty(S)
                Rhs1 = Rhs1 + dt * obj.beta * S;
            end

            if isAugmented
                %< Construct augmented RHS vector
                Rhs = cell(2, 1);
                Rhs{1} = Rhs1;
                Rhs{2} = C;
                Rhs = mdemat.common.linalg.block(Rhs);
            else
                %< Regular RHS
                Rhs = Rhs1;
            end

            obj.setStageRhs(0,Rhs);
        end

        function U = stage(obj, L, F, S, M, P, A, B, C, dt)
            % STAGE Compute a single stage of the BDF method.

            %< Detect augmented mode
            isAugmented = ~isempty(P) || ~isempty(A) || ...
                ~isempty(B) || ~isempty(C);

            t0 = obj.evaluationTime();
            U0 = obj.U0{1};
            nonlinear = ~isempty(F) || isa(L, 'function_handle') || isa(S, 'function_handle') || ...
                isa(P, 'function_handle') || isa(A, 'function_handle') || ...
                isa(B, 'function_handle') || isa(C, 'function_handle');

            stageSource = S;
            if isAugmented
                %< Evaluate operators for augmented system
                Le = obj.evalOp(L, U0, [t0 + dt, t0]);
                Se = obj.evalOp(S, U0, [t0 + dt, t0]);
                if isstruct(S), stageSource = Se; end
                Fe = obj.evalOp(F, U0, [t0 + dt, t0]);
                if ~isempty(Fe)
                    if isempty(Se), Se = Fe; else, Se = Se+Fe; end
                end
                Pe = obj.evalOp(P, U0, [t0 + dt, t0]);
                [Ae, Be, Ce] = obj.constraintData(A, B, C, U0, [t0+dt, t0]);

                % Matrix equality controls factorization reuse.
                if ~nonlinear, obj.setLhs(Le, M, Pe, Ae, Be, dt, t0+dt); end
                %< Evaluate Rhs mass term for all previous time levels
                if isempty(M)
                    Me = [];
                elseif isa(M, 'function_handle') || isstruct(M)
                    m = min(obj.Time.Count, obj.NSteps);
                    h = [dt, obj.AcceptedStepSizes];
                    Me = cell(1, m);
                    for j = 1:m
                        tj = t0 + dt - sum(h(1:j));
                        Me{j} = obj.evalMRhs(j, M, [t0 + dt, tj]);
                    end
                else
                    Me = M;
                end

                %< Construct augmented Rhs vector
                obj.setRhs(Se, Me, Ce, dt, [t0+dt, t0]);
            else
                %< Regular BDF system
                Le = obj.evalOp(L, U0, [t0 + dt, t0]);
                Se = obj.evalOp(S, U0, [t0 + dt, t0]);
                if isstruct(S), stageSource = Se; end
                Fe = obj.evalOp(F, U0, [t0 + dt, t0]);
                if ~isempty(Fe)
                    if isempty(Se), Se = Fe; else, Se = Se+Fe; end
                end

                %< Update Lhs matrix if step size changed
                if ~nonlinear, obj.setLhs(Le, M, [], [], [], dt, t0+dt); end
                %< Evaluate Rhs mass term for all previous time levels
                if isempty(M)
                    Me = [];
                elseif isa(M, 'function_handle') || isstruct(M)
                    m = min(obj.Time.Count, obj.NSteps);
                    h = [dt, obj.AcceptedStepSizes];
                    Me = cell(1, m);
                    for j = 1:m
                        tj = t0 + dt - sum(h(1:j));
                        Me{j} = obj.evalMRhs(j, M, [t0 + dt, tj]);
                    end
                else
                    Me = M;
                end

                %< Construct Rhs vector
                obj.setRhs(Se, Me, [], dt, [t0+dt, t0]);
            end

            if nonlinear
                mass = obj.evalMLhs(M, t0+dt);
                if isAugmented, prescribed = Ce; else, prescribed = []; end
                obj.setRhs([], Me, prescribed, dt, [t0+dt, t0]);
                base = obj.Solver.Rhs(1:size(mass, 1));
                residual = @(candidate) obj.implicitResidual(candidate, mass, base, ...
                    dt*obj.beta, L, F, stageSource, P, A, B, C, [t0+dt, t0]);
                equation=struct('Mass',mass,'Base',base,'Factor',dt*obj.beta);
                U = obj.solveImplicitStage(residual, U0, equation);
            else
                U = obj.Solver.solve();
            end
        end
    end

    methods (Abstract,Access=protected)
        % SETCOEFFICIENTS Set BDF coefficients for variable step sizes.
        obj = setCoefficients(obj, step)
    end
    methods (Sealed,Access=protected)
        function installMethodCoefficients(obj,coefficients)
            obj.alpha=coefficients.alpha;
            obj.beta=coefficients.beta;
        end
    end
    methods (Access=protected)
        function workspace=captureMethodWorkspace(obj)
            workspace=struct('alpha',obj.alpha,'beta',obj.beta);
        end
        function restoreMethodWorkspace(obj,workspace)
            obj.requireRuntimeFields(workspace,{'alpha','beta'});
            obj.alpha=workspace.alpha;
            obj.beta=workspace.beta;
        end
    end

end
