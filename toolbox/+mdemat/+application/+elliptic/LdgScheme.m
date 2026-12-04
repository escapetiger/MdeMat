classdef LdgScheme < mdemat.application.elliptic.PoissonScheme
    % LDGSCHEME Base class for all LDG schemes solving Poisson equations.
    %
    %   LdgScheme implements an LDG scheme for solving Poisson
    %   equations.
    %
    % See also:
    %   mdemat.application.elliptic.PoissonScheme

    properties (Constant)
        Name = 'LDG' % Scheme name
    end

    properties
        Laplace % Laplace assembly
        Source % Source assembly
    end

    methods
        function obj = LdgScheme(varargin)
            obj@mdemat.application.elliptic.PoissonScheme(varargin{:});
            obj.completeConstruction('mdemat.application.elliptic.LdgScheme');
        end

        function state = initialize(obj, state)
            % INITIALIZE Initialize the Poisson scheme.
            %
            %   state = initialize(obj, state) sets up the Poisson scheme
            %   by assembling the elliptic operator, setting up source
            %   terms, and preparing the linear system for solving.

            arguments
                obj mdemat.application.elliptic.LdgScheme
                state mdemat.custom.execution.SpatialState
            end

            %< Laplace operator
            obj.Laplace = mdemat.custom.dg.AdjointAssembly( ...
                state.XDisc, obj.Config.bcType, obj.Config.xPenaltyType);

            %< Source operator
            obj.Source = @(varargin) mdemat.application.elliptic.internal.projectSource(state.XDisc,varargin{:}, ...
                periodic=strcmp(obj.Config.bcType,'periodic'),compatibilityTolerance=obj.Config.compatibilityTolerance);

            %< Add degrees of freedom and coefficients
            state.setDof('U', []);
            state.setDof('Q', []);

            %< Set LHS and RHS terms
            timer = obj.getObserver('timer');
            if ~isempty(timer)
                [~, interval] = timer.start(record='Assembly');
                assemblyGuard = onCleanup(@() timer.cancel(interval));
            end
            obj.setLhsTerm(state);
            if ~isempty(timer), timer.stop(interval=interval); end
            obj.setRhsTerm(state);
        end

        function state = step(obj, state)
            % STEP Solve the Poisson equation.
            %
            %   state = step(obj, state) solves the linear system using
            %   the assembled matrices. The method applies appropriate
            %   boundary conditions and returns the updated state with
            %   the solution coefficients.

            arguments
                obj mdemat.application.elliptic.LdgScheme
                state mdemat.custom.execution.SpatialState
            end

            ng = state.XDisc.NGlobalDofs; nd = state.XDisc.NDims;
            auxiliary = ng+(1:nd*ng); primary = 1:ng;
            periodic = strcmp(obj.Config.bcType,'periodic');
            branch = 'ldg-full-mixed'; solvedSize = size(obj.A,1);
            if isequal(obj.A(auxiliary,auxiliary),speye(nd*ng))
                % P3 -> P4: exact algebraic elimination of the identity Q block.
                retained = primary;
                if periodic, retained = [retained,size(obj.A,1)]; end
                left = obj.A(auxiliary,retained); right = obj.A(retained,auxiliary);
                matrix = obj.A(retained,retained)-right*left;
                rhs = obj.b(retained)-right*obj.b(auxiliary);
                [potential,statistics] = obj.Solver.solve(A=matrix,b=rhs);
                solvedSize = size(matrix,1); branch = 'ldg-schur'; multiplier = [];
                gradient = obj.b(auxiliary)-left*potential;
                if periodic, multiplier = potential(end); potential = potential(1:end-1); end
                packed = [potential;gradient;multiplier];
            else
                % Preserve a caller-supplied valid full system if the auxiliary
                % workspace was deliberately changed from the built-in identity.
                [packed,statistics] = obj.Solver.solve(A=obj.A,b=obj.b);
            end
            residual = obj.b-obj.A*packed;
            if any(~isfinite(packed),'all') || any(~isfinite(residual),'all')
                error('mdemat:elliptic:MixedResidualFailed','The reconstructed mixed solution and residual must be finite.');
            end
            % Use one component scale for both vectors. Their unscaled norms,
            % and even abs(complex(realmax,realmax)), need not be representable.
            % Scaling preserves the original absolute/relative criterion.
            pivot = max([abs(real(residual));abs(imag(residual));abs(real(obj.b));abs(imag(obj.b))],[],'all');
            residualNorm = norm(residual);
            if pivot == 0
                relative = 0; scaledResidual = 0; threshold = 0;
            else
                scaledResidual = norm(residual/pivot); scaledRhs = norm(obj.b/pivot);
                if scaledRhs == 0, relative = Inf;
                else, relative = scaledResidual/scaledRhs;
                end
                threshold = max(obj.Solver.AbsoluteTolerance/pivot,obj.Solver.KrylovOpts.tol*scaledRhs);
            end
            if scaledResidual > threshold
                error('mdemat:elliptic:MixedResidualFailed','Scaled mixed LDG residual %g exceeds %g.',scaledResidual,threshold);
            end
            obj.LastSolveReport = struct('Branch',branch,'MixedSystemSize',size(obj.A,1), ...
                'SolvedSystemSize',solvedSize,'ResidualNorm',residualNorm, ...
                'RelativeResidual',relative,'Tolerance',obj.Solver.KrylovOpts.tol, ...
                'Converged',true,'Statistics',statistics);
            if periodic, packed = packed(1:end-1); end
            values = reshape(packed,ng,nd+1);
            state.Dofs.U = values(:,1); state.Dofs.Q = values(:,2:end);
        end

    end

    methods (Access = protected)
        function obj = setup(obj)
            % SETUP Setup default configuration options for Poisson schemes.

            %< Call parent setup
            obj = setup@mdemat.application.elliptic.PoissonScheme(obj);

            %< Add LDG-specific required configuration options
            obj.addConfig('xBasisOrder', default=1, ...
                validator=@(x) isnumeric(x) && isscalar(x) && (x > 0));
            obj.addConfig('xBasisType', default='nodal', ...
                validator=@(x) (ischar(x) || isstring(x)) && ismember(lower(x), {'modal', 'nodal'}));
            obj.addConfig('xBasisPattern', default='Q', ...
                validator=@(x) (ischar(x) || isstring(x)) && ismember(upper(x), {'P', 'Q'}));
            obj.addConfig('xPenaltyType', default={'boundary', 'right'; 'left', ''}, ...
                validator=@(x) iscell(x) && isequal(size(x), [2, 2]));
            obj.addConfig('hasAuxiliaryVariable', default=true, ...
                validator=@(x) isscalar(x) && (islogical(x) || ...
                (isnumeric(x) && ismember(x, [0, 1]))));
        end

        function obj = configure(obj)
            % CONFIGURE Generate Poisson-specific configuration
            % dependencies.

            %< Call parent configure
            obj = configure@mdemat.application.elliptic.PoissonScheme(obj);

            %< Determine spatial discretization identifier
            xId = sprintf('%s%d', upper(obj.Name), obj.Config.xBasisOrder);
            obj.setDerived('xId', xId);

            %< Set plot title
            eId = obj.Config.eId;
            obj.setDerived('titlePrefix', sprintf('%s with %s', eId, xId));

            %< Set components
            components = obj.Config.components;
            if ~isfield(components,'U'), components.U = 1; end
            if obj.Config.hasAuxiliaryVariable && ~isfield(components,'Q')
                if ~isempty(obj.Config.nDims), components.Q = 1:obj.Config.nDims;
                else, components.Q = 1;
                end
            end

            obj.setConfig('components', components);
        end

        function obj = setLhsTerm(obj, state)
            % SETLHSTERM Assemble left-hand side matrix.

            D = obj.Laplace.assemblePair(eye(state.nXDims));
            nd = state.XDisc.NDims;
            ng = state.XDisc.NGlobalDofs;
            obj.A = repmat({sparse(ng, ng)}, nd+1, nd+1);
            for d = 1:nd
                obj.A{1, 1} = obj.A{1, 1} - D{1, 1}{d};
                obj.A{1, d+1} = -D{1, 2}{d};
                obj.A{d+1, 1} = -D{2, 1}{d};
            end
            for d = 1:nd
                obj.A{d+1, d+1} = speye(ng, ng);
            end
            obj.A = mdemat.common.linalg.block(obj.A);

            if strcmpi(obj.Config.bcType, 'periodic')
                c = obj.Source(@(x) ones(1, size(x, 2)));
                ell = state.XDisc.integrationWeights();
                c = [c; repmat(sparse(ng, 1), nd, 1)];
                ell = [ell; repmat(sparse(ng, 1), nd, 1)];
                obj.A = [obj.A, c; ell.', 0];
            end
        end

        function obj = setRhsTerm(obj, state)
            % SETRHSTERM Set up right-hand side vector.

            ng = state.XDisc.NGlobalDofs;
            obj.b = repmat({sparse(ng, 1)}, state.XDisc.NDims + 1, 1);
            f = obj.Source(obj.Config.force);
            if ~isequal(size(f),[ng,1]) || any(~isfinite(f),'all')
                error('mdemat:elliptic:InvalidForce','Force must represent one finite scalar field.');
            end
            obj.b{1} = f;
            if strcmpi(obj.Config.bcType, 'periodic')
                mdemat.application.elliptic.internal.periodicCompatibility(state.XDisc,f,obj.Config.compatibilityTolerance);
                obj.b = vertcat(obj.b{:});
                obj.b = [obj.b; 0];
                return;
            end
            b0 = obj.Laplace.assembleBoundaryPair(eye(state.nXDims), ...
                @(x) mdemat.application.internal.boundaryValues(obj.Config.bc,x,0));
            for d = 1:state.XDisc.NDims
                obj.b{1} = obj.b{1} + b0{1, 1}{d};
                obj.b{d+1} = b0{2, 1}{d};
            end
            obj.b = vertcat(obj.b{:});
        end
    end
end
