classdef PoissonScheme < mdemat.custom.execution.SteadyScheme
    % POISSONSCHEME Base class for all schemes solving poisson equations.
    %
    %   PoissonScheme implements a numerical scheme for solving poisson
    %   equations. This base class defines the basic validation and parse
    %   logic of configuration struct.
    %
    % See also:
    %   mdemat.custom.execution.SteadyScheme

    properties
        Solver % Linear solver
        A % LHS matrix
        b % RHS vector
    end
    
    properties (SetAccess = protected)
        LastSolveReport (1,1) struct = struct()
    end

    methods
        function obj = PoissonScheme(options)
            % POISSONSCHEME Construct an instance of PoissonScheme.
            %
            %   obj = PoissonScheme() creates a PoissonScheme with default
            %   configuration.
            %
            %   obj = PoissonScheme(file=file) creates a PoissonScheme and
            %   loads configuration from the specified @a filename.
            %
            %   obj = PoissonScheme(config=config) creates a PoissonScheme
            %   with the specified @a config configuration.
            %
            %   obj = PoissonScheme(file=file, config=config) loads
            %   configuration from file and then overrides with struct
            %   values.
            
            arguments
                options.file {mustBeTextScalar} = ''
                options.config = struct()
            end

            obj@mdemat.custom.execution.SteadyScheme(file=options.file, config=options.config);

            obj.Solver = mdemat.common.linalg.DirectSolver(nnzTh=Inf,condTh=Inf,method="direct");
            obj.A = [];
            obj.b = [];
            obj.completeConstruction('mdemat.application.elliptic.PoissonScheme');
        end
    end

    methods (Access = protected)
        function keys=nonModelConfigurationKeys(obj)
            keys=[nonModelConfigurationKeys@mdemat.custom.execution.SteadyScheme(obj),{'eId','errorTypes','exact','components'}];
        end

        function value=captureMethodWorkspace(obj)
            value=struct('Solver',obj.Solver,'A',obj.A,'b',obj.b,'LastSolveReport',obj.LastSolveReport, ...
                'SolverWorkspace',[]);
            if ~isempty(obj.Solver),value.SolverWorkspace=obj.Solver.captureWorkspace();end
        end
        function restoreMethodWorkspace(obj,value)
            obj.Solver=value.Solver;obj.A=value.A;obj.b=value.b;obj.LastSolveReport=value.LastSolveReport;
            if ~isempty(obj.Solver),obj.Solver.restoreWorkspace(value.SolverWorkspace);end
        end

        function obj = setup(obj)
            % SETUP Setup default configuration options for Poisson schemes.
            
            %< Call parent setup
            obj = setup@mdemat.custom.execution.SteadyScheme(obj);
            
            %< Add Poisson-specific required configuration options
            obj.addConfig('bc', default=[], ...
                validator=@(x) true);
            obj.addConfig('force', default=@(x) 0, ...
                validator=@(x) isa(x,'function_handle') || isnumeric(x) && isscalar(x) && isfinite(x));
            obj.addConfig('compatibilityTolerance',default=1e-10, ...
                validator=@(x) isnumeric(x)&&isreal(x)&&isscalar(x)&&isfinite(x)&&x>=0);
            obj.addConfig('eId', default='Poisson', ...
                validator=@(x) (ischar(x) || isstring(x)));
            obj.addConfig('errorTypes', default={'L1', 'L2', 'max'}, ...
                validator=@(x) iscell(x) && all(cellfun(@(y) ischar(y) || isstring(y), x)));
            obj.addConfig('exact', default=struct(), ...
                validator=@(x) isstruct(x) || isempty(x));
            obj.addConfig('components', default=struct(), ...
                validator=@(x) isstruct(x) && isscalar(x) && all(structfun(@validComponents,x)));
        end

        function obj = configure(obj)
            % CONFIGURE Generate Poisson-specific configuration
            % dependencies.

            %< Call parent configure
            obj = configure@mdemat.custom.execution.SteadyScheme(obj);

            % References are optional assessment data, never solve inputs.
            exact = obj.Config.exact;
            if isempty(exact)
                exact = struct();
            end
            if ~isfield(exact, 'U')
                exact.U = [];
            end
            if ~isfield(exact, 'Q')
                exact.Q = [];
            end
            obj.setConfig('exact', exact);
            
            %< Determine boundary condition type based on bc value
            if isempty(obj.Config.bc)
                obj.setDerived('bcType', 'periodic');
            else
                obj.setDerived('bcType', 'dirichlet');
            end
        end
    end
end

function valid = validComponents(value)
valid = isnumeric(value) && isreal(value) && (isempty(value) || isvector(value)) && ...
    all(isfinite(value) & value > 0 & value == fix(value),'all') && numel(unique(value)) == numel(value);
end
