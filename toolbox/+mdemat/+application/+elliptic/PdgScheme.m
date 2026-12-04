classdef PdgScheme < mdemat.application.elliptic.PoissonScheme
    % PDGSCHEME Base class for PDG schemes solving Poisson equations.
    %
    %   PdgScheme implements a PDG scheme for solving Poisson
    %   equations. The PDG scheme is a variant of the DG scheme
    %   that solves only the primal formulation of the Poisson equation.
    %   It can be derived from the LDG scheme by eliminating the
    %   dual variables and constraints.
    %
    % See also:
    %   mdemat.application.elliptic.PoissonScheme

    properties (Constant)
        Name = 'PDG' % Scheme name
    end
    
    properties
        Laplace % Laplace assembly
        Source % Source assembly
    end
    
    methods
        function obj = PdgScheme(varargin)
            obj@mdemat.application.elliptic.PoissonScheme(varargin{:});
            obj.completeConstruction('mdemat.application.elliptic.PdgScheme');
        end

        function state = initialize(obj, state)
            % INITIALIZE Initialize the PDG scheme.
            %
            %   state = initialize(obj, state) sets up the PDG scheme
            %   by assembling the elliptic operator, setting up source
            %   terms, and preparing the linear system for solving.
            
            arguments
                obj mdemat.application.elliptic.PdgScheme
                state mdemat.custom.execution.SpatialState
            end
            
            %< Laplace operator
            obj.Laplace = mdemat.custom.dg.EllipticAssembly( ...
                state.XDisc, obj.Config.bcType, obj.Config.xPenaltyType);
            
            %< Source operator
            obj.Source = @(varargin) mdemat.application.elliptic.internal.projectSource(state.XDisc,varargin{:}, ...
                periodic=strcmp(obj.Config.bcType,'periodic'),compatibilityTolerance=obj.Config.compatibilityTolerance);
            
            %< Add degrees of freedom and coefficients
            state.setDof('U', []);
            
            %< Set LHS and RHS terms
            timer = obj.getObserver('timer');
            if ~isempty(timer)
                [~, interval] = timer.start(record='Assembly');
                assemblyGuard = onCleanup(@() timer.cancel(interval));
            end
            obj.setLhsTerm(state);
            obj.setRhsTerm(state);
            if ~isempty(timer), timer.stop(interval=interval); end
        end
        
        function state = step(obj, state)
            % STEP Solve the Poisson equation.
            %
            %   state = step(obj, state) solves the linear system using
            %   the assembled matrices. The method applies appropriate
            %   boundary conditions and returns the updated state with
            %   the solution coefficients.
            
            arguments
                obj mdemat.application.elliptic.PdgScheme
                state mdemat.custom.execution.SpatialState
            end
            
            [potential,statistics] = obj.Solver.solve(A=obj.A,b=obj.b);
            if strcmp(obj.Config.bcType,'periodic'), potential = potential(1:end-1); end
            state.Dofs.U = potential;
            obj.LastSolveReport = struct('Branch','pdg-primal','SolvedSystemSize',size(obj.A,1), ...
                'RelativeResidual',statistics.relativeResidual,'Converged',statistics.converged,'Statistics',statistics);
        end
        
    end
    
    methods (Access = protected)
        function obj = setup(obj)
            % SETUP Setup default configuration options for DG schemes.
            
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
        end

        function obj = configure(obj)
            % CONFIGURE Generate DG-specific configuration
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

            obj.setConfig('components', components);
        end

        function obj = setLhsTerm(obj, state)
            % SETLHSTERM Assemble left-hand side matrix.

            obj.A = -obj.Laplace.assembleMatrix(eye(state.nXDims));
            if strcmpi(obj.Config.bcType, 'periodic')
                c = obj.Source(@(x) ones(1, size(x, 2)));
                ell = state.XDisc.integrationWeights();
                obj.A = [obj.A, c; ell.', 0];
            end
        end
        
        function obj = setRhsTerm(obj, state)
            % SETRHSTERM Set up right-hand side vector.

            f = obj.Source(obj.Config.force);
            if ~isequal(size(f),[state.XDisc.NGlobalDofs,1]) || any(~isfinite(f),'all')
                error('mdemat:elliptic:InvalidForce','Force must represent one finite scalar field.');
            end
            obj.b = f;
            if strcmpi(obj.Config.bcType, 'periodic')
                mdemat.application.elliptic.internal.periodicCompatibility(state.XDisc,f,obj.Config.compatibilityTolerance);
                obj.b = [obj.b; 0];
                return; 
            end
            b0 = obj.Laplace.assembleVector(eye(state.nXDims), ...
                @(x) mdemat.application.internal.boundaryValues(obj.Config.bc,x,0));
            obj.b = obj.b + b0;
        end
    end
end
