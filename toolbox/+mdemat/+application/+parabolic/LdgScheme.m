classdef LdgScheme < mdemat.application.parabolic.DiffusionScheme
    % LDGSCHEME Local discontinuous Galerkin scheme for diffusion equations.
    %
    %   LdgScheme implements a local discontinuous Galerkin method for solving
    %   diffusion equations using discontinuous Galerkin discretization.
    %   The scheme supports both periodic and Dirichlet boundary conditions
    %   with elliptic assembly operations.
    %
    % See also:
    %   mdemat.application.parabolic.DiffusionScheme 

    properties (Constant)
        Name = 'LDG' % Scheme name
    end

    properties
        Assembly % Diffusion assembly
    end

    methods
        function obj = LdgScheme(options)
            % LDGSCHEME Constructor for LdgScheme.
            %
            %   obj = LdgScheme() creates a local discontinuous Galerkin
            %   scheme with default configuration.
            %
            %   obj = LdgScheme(file=file) creates a local discontinuous
            %   Galerkin scheme and loads configuration from the specified
            %   @a filename.
            %
            %   obj = LdgScheme(config=config) creates a local
            %   discontinuous Galerkin scheme with the specified @a config
            %   configuration.
            %
            %   obj = LdgScheme(file=file, config=config) loads
            %   configuration from file and then overrides with struct
            %   values.
            %
            arguments
                options.file {mustBeTextScalar} = ''
                options.config = struct()
                options.integrator = []
            end
            
            obj@mdemat.application.parabolic.DiffusionScheme(file=options.file, config=options.config,integrator=options.integrator);
            obj.Assembly = [];
            obj.completeConstruction('mdemat.application.parabolic.LdgScheme');
        end

        function state = initialize(obj, state)
            % INITIALIZE Initialize the local scheme.
            %
            %   state = initialize(obj, state) sets up the LDG scheme by
            %   assembling the local diffusion operator, fitting initial
            %   conditions, and preparing visualization components.
            %
            arguments
                obj mdemat.application.parabolic.LdgScheme
                state mdemat.custom.execution.SpatialState
            end

            state = obj.prepare(state);
            state.setDof('U',state.XDisc.fit(obj.Config.ic));
        end

        function state = prepare(obj,state)
            %PREPARE Rebuild numerical operators without resetting accepted data.
            arguments
                obj mdemat.application.parabolic.LdgScheme
                state mdemat.custom.execution.SpatialState
            end
            state.bindTimeSource(@()obj.TDisc.Time.Now);
            obj.Diffusivity = mdemat.application.parabolic.internal.diffusivityTensor(obj.Config.diffusion,state.XDisc.NDims);
            obj.Assembly=obj.createAssembly(state.XDisc);
            obj.setLinearTerm(state);
            obj.setSourceTerm(state);
        end

        function state = preStep(obj, state)
            % PRESTEP Preprocess operations before time step.
            %
            %   state = preStep(obj, state) performs preprocessing
            %   including time step size computation based on CFL condition
            %   and coefficient updates for multi-step methods.
            %
            arguments
                obj mdemat.application.parabolic.LdgScheme
                state mdemat.custom.execution.SpatialState
            end

            policy = mdemat.application.internal.configureTimeStep( ...
                obj.Config,state.XDisc,obj.TDisc,'diffusion',obj.Diffusivity);
            obj.setModelDerived('timeStepPolicy',policy);
        end

        function state = step(obj, state)
            % STEP Perform one time step.
            %
            %   state = step(obj, state) advances the solution by one time
            %   step using the upwind scheme. The method updates the
            %   solution history and applies the diffusion operator with
            %   appropriate boundary conditions.
            %
            arguments
                obj mdemat.application.parabolic.LdgScheme
                state mdemat.custom.execution.SpatialState
            end

            %< Update ODE integrator with current solution
            obj.TDisc.update(state.Dofs.U);

            %< Perform ODE integration step
            state.Dofs.U = obj.TDisc.step(L=obj.L, S=obj.S);
        end

        function state = postStep(obj, state)
            % POSTSTEP Postprocess operations after time step.
            %
            %   state = postStep(obj, state) performs postprocessing
            %   including visualization updates and timeline advancement
            %   for the next integration step.
            %
            arguments
                obj mdemat.application.parabolic.LdgScheme
                state mdemat.custom.execution.SpatialState
            end

            %< Advance timeline for next step
            obj.TDisc.advance();
        end
    
    end

    methods (Access = protected)
        function assembly=createAssembly(obj,space)
            assembly=mdemat.custom.dg.EllipticAssembly(space,obj.Config.bcType,obj.Config.xPenaltyType);
        end

        function obj = setup(obj)
            % SETUP Setup default configuration options for LDG schemes.
            
            %< Call parent setup
            obj = setup@mdemat.application.parabolic.DiffusionScheme(obj);
            
            %< Add LDG-specific required configuration options
            obj.addConfig('xBasisOrder', default=1, ...
                validator=@(x) isnumeric(x) && isscalar(x) && (x > 0));
            obj.addConfig('xBasisType', default='nodal', ...
                validator=@(x) (ischar(x) || isstring(x)) && ismember(lower(x), {'modal', 'nodal'}));
            obj.addConfig('xBasisPattern', default='Q', ...
                validator=@(x) (ischar(x) || isstring(x)) && ismember(upper(x), {'P', 'Q'}));
            obj.addConfig('xPenaltyType', default={'', 'right'; 'left', ''}, ...
                validator=@(x) iscell(x) && isequal(size(x), [2, 2]));
        end

        function obj = configure(obj)
            % CONFIGURE Generate LDG-specific configuration dependencies.
            
            %< Call parent configure
            obj = configure@mdemat.application.parabolic.DiffusionScheme(obj);

            %< Determine spatial discretization identifier
            xId = sprintf('%s%d', upper(obj.Name), obj.Config.xBasisOrder);
            obj.setDerived('xId', xId);

            %< Set plot title
            eId = obj.Config.eId;
            obj.setDerived('titlePrefix', sprintf('%s with %s', eId, xId));

        end

    end

    methods (Access = protected)
        function obj = setLinearTerm(obj, state) %#ok<INUSD>
            % SETLINEARTERM Assemble linear operator sparse matrix.

            field = obj.Diffusivity;
            obj.L = obj.Assembly.assembleMatrix(field);
        end

        function obj = setSourceTerm(obj, ~)
            % SETSOURCETERM Set up source term for boundary conditions.

            switch obj.Config.bcType
                case 'periodic'
                    obj.S = [];
                case 'dirichlet'
                    % Boundary lifting depends on physical time, not on the
                    % current unknown; declare this before implicit stages.
                    obj.S = struct('timeFunction',@(t)obj.computeSourceTerm(t));
            end
        end

        function S = computeSourceTerm(obj, t)
            % COMPUTESOURCETERM Compute source term for boundary conditions.

            func = obj.Config.bc;
            field = obj.Diffusivity;
            S = obj.Assembly.assembleVector(field, ...
                @(x) mdemat.application.internal.boundaryValues(func,x,t));
        end
    end
end
