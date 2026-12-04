classdef BeIntegrator < mdemat.common.dae.structured.ConstrainedIntegrator
    % BEINTEGRATOR Backward Euler integrator.
    %
    %   BeIntegrator implements the Backward Euler method, a first-order
    %   implicit time integration scheme for solving ordinary differential
    %   equations of the form:
    %
    %   \f[
    %     \frac{\mathrm{d}(Mu)}{\mathrm{d}t} = Lu + F(u) + S,
    %   \f]
    %
    %   where \f$M\f$ is a mass operator, \f$L\f$ is a linear operator,
    %   \f$F(u)\f$ is a nonlinear operator, and \f$S\f$ is a source term.
    %   Any of these terms can be empty. For mass operator, it means it
    %   reduces to an identity. For linear, nonlinear and source terms,
    %   it means they vanish from the equation. The method is A-stable
    %   and suitable for stiff problems.
    %
    %   The Backward Euler method is the simplest implicit method,
    %   requiring only one function evaluation per time step but involving
    %   the solution of a linear system at each step.
    %
    % See also:
    %   mdemat.common.dae.structured.ConstrainedIntegrator, mdemat.common.dae.structured.BdfIntegrator,
    %   mdemat.common.dae.structured.FeIntegrator

    properties (Constant)
        Order = 1 % Accuracy order of the Backward Euler method
    end

    methods
        function obj = BeIntegrator(final)
            % BEINTEGRATOR Constructor for BeIntegrator.
            %
            %   obj = BeIntegrator(final) creates a Backward Euler
            %   integrator with the specified final time.

            arguments
                final {mustBeNumeric}
            end

            obj@mdemat.common.dae.structured.ConstrainedIntegrator(1, 1, final);
            obj.resetSolvers(0,struct());
        end

        function obj = reset(obj, options)
            % RESET Reset the BE integrator to initial state.
            %
            %   obj = reset(obj) calls the parent reset method and resets
            %   the underlying linear solver.

            arguments
                obj mdemat.common.dae.structured.BeIntegrator
                options.linOpts struct = struct() % Linear solver options
            end

            reset@mdemat.common.dae.structured.ConstrainedIntegrator(obj);

            obj.resetSolvers(0,options.linOpts);
        end

    end

    methods (Access=protected)
        function U = computeStep(obj, options)
            % STEP Advance one time step using the Backward Euler method.
            %
            %   U = step(obj, L=L, F=F, S=S, M=M) performs a complete time
            %   step by solving the implicit Backward Euler system. For
            %   Backward Euler, this is equivalent to computing a single
            %   stage.
            %
            %   U = step(obj, L=L, F=F, S=S, M=M, P=P, A=A, B=B, C=C)
            %   performs a complete time step for augmented Backward Euler
            %   systems.

            arguments
                obj mdemat.common.dae.structured.BeIntegrator
                options.L = [] % Linear operator
                options.F = [] % Nonlinear operator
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

            U = obj.stage(options.L, options.F, options.S, options.M, ...
                options.P, options.A, options.B, options.C, dt);
        end
    end

    methods (Access = protected)
        function obj = setLhs(obj, L, M, P, A, B, dt, t, ~)
            % SETLhs Set the left-hand side matrix for the Backward Euler system.

            U0 = obj.U0{1};

            isAugmented = ~isempty(P) || ~isempty(A) || ~isempty(B);

            %< Evaluate mass operator for LHS
            Me = obj.evalMLhs(M, t(1));

            %< Evaluate linear operator if provided
            if ~isempty(L)
                Le = obj.evalOp(L, U0, t);
            else
                Le = [];
            end

            if isAugmented
                %< Construct augmented block matrix
                Lhs = cell(2, 2);

                %< Block (1,1): M - dt*L
                Lhs{1, 1} = Me;
                if ~isempty(Le)
                    Lhs{1, 1} = Lhs{1, 1} - dt * Le;
                end

                %< Block (1,2): -dt*P
                if ~isempty(P)
                    Pe = obj.evalOp(P, U0, t);
                    Lhs{1, 2} = -dt * Pe;
                else
                    Lhs{1, 2} = [];
                end

                %< Block (2,1): A
                Lhs{2, 1} = A;

                %< Block (2,2): B
                Lhs{2, 2} = B;

                Lhs = obj.assembleAugmentedMatrix(Lhs);
            else
                %< Regular: M - dt*L
                Lhs = Me;
                if ~isempty(Le)
                    Lhs = Lhs - dt * Le;
                end
            end

            %< Set LHS in solver and precompute factorization
            obj.prepareStageMatrix(0,Lhs);
            obj.Solver.precompute();
        end

        function obj = setRhs(obj, F, S, M, C, dt, t, U)
            % SETRhs Set the right-hand side vector for the Backward Euler system.

            isAugmented = ~isempty(C);

            if ~isempty(U)
                U0 = U;
            else
                U0 = obj.U0{1};
            end

            %< Evaluate RHS mass operator
            Me = obj.evalMRhs([], M, t);

            %< Add mass term contribution from previous solution
            if isempty(Me)
                Rhs1 = U0;
            elseif iscell(Me)
                if isAugmented
                    Rhs1 = Me{2} * U0(1:size(Me{2}, 2));
                    if ~isempty(Me{1})
                        Rhs1 = Rhs1 + Me{1}(1:size(Me{2}, 2));
                    end
                else
                    Rhs1 = Me{2} * U0;
                    if ~isempty(Me{1})
                        Rhs1 = Rhs1 + Me{1};
                    end
                end
            else
                if isAugmented
                    Rhs1 = Me * U0(1:size(Me, 2));
                else
                    Rhs1 = Me * U0;
                end
            end

            %< Add nonlinear term contribution
            if ~isempty(F)
                Fe = obj.evalOp(F, U, t);
                Rhs1 = Rhs1 + dt * Fe;
            end

            %< Add source term contribution
            if ~isempty(S)
                Se = obj.evalOp(S, U, t);
                Rhs1 = Rhs1 + dt * Se;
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
            % STAGE Compute the single stage of the Backward Euler method.

            U0 = obj.U0{1};
            t0 = obj.evaluationTime();
            t1 = t0 + dt;

            [left, right, prescribed] = obj.constraintData(A, B, C, U0, [t1, t0]);
            nonlinear = ~isempty(F) || isa(L, 'function_handle') || ...
                isa(S, 'function_handle') || isa(P, 'function_handle') || ...
                isa(A, 'function_handle') || isa(B, 'function_handle') || isa(C, 'function_handle');
            if nonlinear
                mass = obj.evalMLhs(M, t1);
                obj.setRhs([], [], M, prescribed, dt, [t1, t0], U0);
                base = obj.Solver.Rhs(1:size(mass, 1));
                stageSource = S;
                if isstruct(S)
                    % A declared pure-time source is constant in this solve.
                    stageSource = obj.evalOp(S, U0, [t1, t0]);
                end
                residual = @(candidate) obj.implicitResidual(candidate, mass, base, ...
                    dt, L, F, stageSource, P, A, B, C, [t1, t0]);
                equation=struct('Mass',mass,'Base',base,'Factor',dt);
                U = obj.solveImplicitStage(residual, U0, equation);
            else
                obj.setLhs(L, M, P, left, right, dt, [t1, t0], U0);
                obj.setRhs(F, S, M, prescribed, dt, [t1, t0], U0);
                U = obj.Solver.solve();
            end
        end
    end
end
