classdef ImexrkIntegrator < mdemat.common.dae.structured.ConstrainedIntegrator
    % IMEXRKINTEGRATOR Implicit-Explicit Runge-Kutta integrator.
    %
    %   ImexrkIntegrator implements IMEX Runge-Kutta methods for solving
    %   ordinary differential equations of the form:
    %
    %   \f[
    %     \frac{\mathrm{d}(Mu)}{\mathrm{d}t} = Lu + F(u) + S(t),
    %   \f]
    %
    %   where \f$M\f$ is a mass operator, \f$L\f$ is a linear operator
    %   (treated implicitly), \f$F(u)\f$ is a nonlinear operator (treated
    %   explicitly), and \f$S(t)\f$ is a source term (treated explicitly).
    %   Any of these terms can be empty (indicating they vanish from the
    %   equation). This approach allows efficient handling of problems with
    %   both stiff linear parts and nonlinear parts that benefit from
    %   explicit treatment.
    %
    %   IMEX methods combine the stability of implicit methods for stiff
    %   linear terms with the efficiency of explicit methods for nonlinear
    %   terms, making them ideal for many PDE applications.
    %
    %   When L is empty, the method reduces to an explicit RK method.
    %   When F and S are empty, the method reduces to a DIRK method.
    %   Empty terms contribute zero to the corresponding evaluations.
    %
    %   Augmented systems with constraints:
    %
    %   \f[
    %     \begin{bmatrix}
    %       M - \Delta t a_{ii} L & -\Delta t a_{ii} P \\
    %       A & B
    %     \end{bmatrix}
    %     \begin{bmatrix}
    %       u^{(i)} \\
    %       \lambda^{(i)}
    %     \end{bmatrix}
    %     =
    %     \begin{bmatrix}
    %       \text{RHS}_u \\
    %       C
    %     \end{bmatrix}
    %   \f]
    %
    %   where P, A, B, C represent constraint coupling terms.
    %
    % See also:
    %   mdemat.common.dae.structured.ConstrainedIntegrator, mdemat.common.dae.structured.DirkIntegrator,
    %   mdemat.common.dae.structured.ExrkIntegrator

    properties (SetAccess=protected)
        AI % Butcher tableau for implicit part (lower triangular matrix)
        bI % Stage weights for implicit part (vector)
        AE % Butcher tableau for explicit part (strictly lower triangular matrix)
        bE % Stage weights for explicit part (vector)
        c % Stage time coefficients (vector)
        KI % Cell array of implicit derivative approximations
        KE % Cell array of explicit derivative approximations
        AugmentSolver
    end

    methods
        function obj = ImexrkIntegrator(nStages, final)
            % IMEXRKINTEGRATOR Constructor for ImexrkIntegrator.
            %
            %   obj = ImexrkIntegrator(nStages, final) creates an IMEX
            %   Runge-Kutta integrator with the specified number of stages
            %   and final time.

            arguments
                nStages {mustBePositive, mustBeInteger}
                final {mustBeNumeric}
            end

            obj@mdemat.common.dae.structured.ConstrainedIntegrator(1, nStages, final);
            obj.KI=cell(obj.NStages,1);obj.KE=cell(obj.NStages,1);
            obj.resetSolvers(obj.NStages+1,struct());
        end

        function obj = reset(obj, options)
            % RESET Reset the IMEX RK integrator to initial state.
            %
            %   obj = reset(obj) clears the derivative approximation
            %   storage for both implicit and explicit parts and calls the
            %   parent reset method.

            arguments
                obj mdemat.common.dae.structured.ImexrkIntegrator
                options.linOpts struct = struct() % Linear solver options
            end

            reset@mdemat.common.dae.structured.ConstrainedIntegrator(obj);
            obj.KI = cell(obj.NStages, 1);
            obj.KE = cell(obj.NStages, 1);
            obj.resetSolvers(obj.NStages+1,options.linOpts);
        end

    end

    methods (Access=protected)
        function U = computeStep(obj, options)
            % STEP Advance one time step using the IMEX RK method.
            %
            %   U = step(obj, L=L, F=F, S=S, M=M) performs a complete time step by
            %   solving implicit stages for the linear term and explicit
            %   evaluations for the nonlinear term, then combining
            %   according to the Butcher tableau weights. Empty terms are
            %   handled gracefully by contributing zero.
            %
            %   U = step(obj, L=L, F=F, S=S, M=M, P=P, A=A, B=B, C=C) performs
            %   a complete time step for augmented IMEX systems with constraints.

            arguments
                obj mdemat.common.dae.structured.ImexrkIntegrator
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

            validateTableau(obj);
            obj.SolveReports = {};
            obj.validateTransferCoupling(options.M, options.L, options.F, options.S, options.P);
            options.M = obj.completeConstraintMass(options.M, options.P, options.A, options.B, options.C);

            dt = obj.effectiveStep(options.dt);

            t0 = obj.evaluationTime();
            U0 = obj.U0{1};
            r = obj.NStages;
            s = r - 1;

            %< Initialize first stage for explicit part
            obj.KE{1} = 0;

            %< Evaluate source term at initial time
            Se = obj.evalOp(options.S, U0, [t0+obj.c(1)*dt, t0]);

            %< Evaluate nonlinear term at initial solution
            Fe = obj.evalOp(options.F, U0, [t0, t0]);

            %< Initialize explicit stage derivative approximation
            obj.KE{1} = 0;

            %< Add nonlinear term contribution
            if ~isempty(Fe)
                obj.KE{1} = obj.KE{1} + Fe;
            end

            %< Add source term contribution
            if ~isempty(Se)
                obj.KE{1} = obj.KE{1} + Se;
            end

            %< Compute all subsequent stages
            U1 = U0;
            for i = 1:s
                U1 = obj.stage(i, options.L, options.F, options.S, options.M, ...
                    options.P, options.A, options.B, options.C, dt);
            end

            if s > 0 && obj.c(end) == 1 && isequal(obj.bI(:).', obj.AI(end, :)) && ...
                    isequal(obj.bE(:).', obj.AE(end, :))
                U = U1;
                return;
            end

            isAugmented = ~isempty(options.P) || ~isempty(options.A) || ~isempty(options.B) || ~isempty(options.C);

            %< Update LHS matrix for final solve if step size changed
            obj.setLhs(s+1, [], options.M, [], [], [], dt, t0+dt);
            %< Evaluate mass term for final solve
            Me = obj.evalMRhs(s+1, options.M, [t0 + dt, t0]);

            %< Add mass term contribution from previous solution
            if isAugmented
                if isempty(Me)
                    Rhs = U0(1:size(Me, 2));
                elseif iscell(Me)
                    Rhs = Me{2} * U0(1:size(Me{2}, 2));
                    if ~isempty(Me{1})
                        Rhs = Rhs + Me{1};
                    end
                else
                    Rhs = Me * U0(1:size(Me, 2));
                end
            else
                if isempty(Me)
                    Rhs = U0;
                elseif iscell(Me)
                    Rhs = Me{2} * U0;
                    if ~isempty(Me{1})
                        Rhs = Rhs + Me{1};
                    end
                else
                    Rhs = Me * U0;
                end
            end

            %< Add weighted explicit derivative terms
            for i = 1:r
                Rhs = Rhs + dt * obj.bE(i) * obj.KE{i};
            end

            %< Add weighted implicit derivative terms
            for i = 1:s
                Rhs = Rhs + dt * obj.bI(i) * obj.KI{i};
            end

            obj.setStageRhs(s+1,Rhs);

            %< Solve for final step approximation
            if isAugmented
                U = obj.Solver{s+1}.solve();
                U = obj.recoverMultipliers(U, options.A, options.B, options.C, [t0+dt, t0]);
            else
                U = obj.Solver{s+1}.solve();
            end
        end
    end

    methods (Access = protected)
        function obj = setLhs(obj, i, L, M, P, A, B, dt, t)
            % SETLHS Set the left-hand side matrix for stage i.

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

                %< Block (1,1): M - dt*AI(i,i)*L
                Lhs{1, 1} = Me;
                if ~isempty(Le)
                    Lhs{1, 1} = Lhs{1, 1} - dt * obj.AI(i, i) * Le;
                end

                %< Block (1,2): -dt*AI(i,i)*P
                if ~isempty(P)
                    Pe = obj.evalOp(P, [], t);
                    Lhs{1, 2} = -dt * obj.AI(i, i) * Pe;
                else
                    Lhs{1, 2} = [];
                end

                %< Block (2,1): A
                Lhs{2, 1} = A;

                %< Block (2,2): B
                Lhs{2, 2} = B;

                Lhs = obj.assembleAugmentedMatrix(Lhs);
            else
                %< Regular: M - dt*AI(i,i)*L
                Lhs = Me;
                if ~isempty(Le)
                    Lhs = Lhs - dt * obj.AI(i, i) * Le;
                end
            end

            obj.prepareStageMatrix(i,Lhs);
            obj.Solver{i}.precompute();
        end

        function obj = setRhs(obj, i, M, C, dt, t)
            % SETRhs Set the right-hand side vector for stage i.

            U0 = obj.U0{1};
            isAugmented = ~isempty(C);

            %< Evaluate RHS mass operator
            Me = obj.evalMRhs(i, M, t);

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

            %< Accumulate terms from previous implicit stages
            for j = 1:(i - 1)
                Rhs1 = Rhs1 + dt * obj.AI(i, j) * obj.KI{j};
            end

            %< Accumulate terms from explicit stages
            for j = 1:i
                Rhs1 = Rhs1 + dt * obj.AE(i + 1, j) * obj.KE{j};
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

            obj.setStageRhs(i,Rhs);
        end

        function U = stage(obj, i, L, F, S, M, P, A, B, C, dt)
            % STAGE Compute stage i of the IMEX RK method.

            t0 = obj.evaluationTime();

            % ---------------------------------------------------------
            % IMPLICIT PART
            % ---------------------------------------------------------
            time = [t0+obj.c(i+1)*dt, t0];
            U0 = obj.U0{1};
            [left, right, prescribed] = obj.constraintData(A, B, C, U0, time);
            linear = obj.evalOp(L, U0, time);
            coupling = obj.evalOp(P, U0, time);
            nonlinear = isa(L, 'function_handle') || isa(P, 'function_handle') || ...
                isa(A, 'function_handle') || isa(B, 'function_handle') || isa(C, 'function_handle');
            obj.setRhs(i, M, prescribed, dt, time);
            if nonlinear
                mass = obj.evalMLhs(M, time(1));
                base = obj.Solver{i}.Rhs(1:size(mass, 1));
                residual = @(candidate) obj.implicitResidual(candidate, mass, base, ...
                    dt*obj.AI(i, i), L, [], [], P, A, B, C, time);
                equation=struct('Mass',mass,'Base',base,'Factor',dt*obj.AI(i,i));
                U = obj.solveImplicitStage(residual, U0, equation);
            else
                obj.setLhs(i, linear, M, coupling, left, right, dt, time(1));
                U = obj.Solver{i}.solve();
            end

            %< Evaluate operators at stage solution for derivative computation
            Le = obj.evalOp(L, U, [t0+obj.c(i+1)*dt, t0]);
            Pe = obj.evalOp(P, U, [t0+obj.c(i+1)*dt, t0]);

            %< Compute implicit derivative approximation
            obj.KI{i} = 0;
            if ~isempty(Le)
                if ~isempty(P) || ~isempty(A) || ~isempty(B) || ~isempty(C)
                    obj.KI{i} = obj.KI{i} + Le * U(1:size(Le, 2));
                else
                    obj.KI{i} = obj.KI{i} + Le * U;
                end
            end
            if ~isempty(Pe)
                obj.KI{i} = obj.KI{i} + Pe * U(end-size(Pe,2)+1:end);
            end

            % ---------------------------------------------------------
            % EXPLICIT PART
            % ---------------------------------------------------------

            %< Evaluate source term at next stage time
            Se = obj.evalOp(S, U, [t0+obj.c(i+1)*dt, t0]);

            %< Evaluate nonlinear term at current stage approximation
            Fe = obj.evalOp(F, U, [t0+obj.c(i+1)*dt, t0]);

            %< Compute explicit derivative approximation
            obj.KE{i + 1} = 0;

            %< Add nonlinear term contribution
            if ~isempty(Fe)
                obj.KE{i + 1} = obj.KE{i + 1} + Fe;
            end

            %< Add source term contribution
            if ~isempty(Se)
                obj.KE{i + 1} = obj.KE{i + 1} + Se;
            end
        end
    end
    methods (Sealed,Access=protected)
        function installMethodCoefficients(obj,coefficients)
            obj.AI=coefficients.AI;
            obj.bI=coefficients.bI;
            obj.AE=coefficients.AE;
            obj.bE=coefficients.bE;
            obj.c=coefficients.c;
        end
        function installAugmentSolver(obj,solver)
            obj.AugmentSolver=solver;
        end
    end
    methods (Access=protected)
        function workspace=captureMethodWorkspace(obj)
            workspace=struct('AI',obj.AI,'bI',obj.bI,'AE',obj.AE,'bE',obj.bE,'c',obj.c,'KI',{obj.KI},'KE',{obj.KE},'AugmentSolver',obj.captureSolverWorkspace(obj.AugmentSolver));
        end
        function restoreMethodWorkspace(obj,workspace)
            obj.requireRuntimeFields(workspace,{'AI','bI','AE','bE','c','KI','KE','AugmentSolver'});
            obj.AI=workspace.AI;
            obj.bI=workspace.bI;
            obj.AE=workspace.AE;
            obj.bE=workspace.bE;
            obj.c=workspace.c;
            obj.KI=workspace.KI;
            obj.KE=workspace.KE;
            obj.AugmentSolver=obj.restoreSolverWorkspace(workspace.AugmentSolver);
        end
    end

end
