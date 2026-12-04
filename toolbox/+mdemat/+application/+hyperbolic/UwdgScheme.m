classdef UwdgScheme < mdemat.application.hyperbolic.AdvectionScheme
    % UWDGSCHEME Upwind discontinuous Galerkin scheme.
    %
    %   UwdgScheme implements an upwind discontinuous Galerkin scheme for
    %   solving advection equations. The method uses upwind numerical fluxes
    %   to handle the hyperbolic nature of advection problems, providing
    %   stability and sharp resolution of solution features.
    %
    %   The upwind flux selection provides natural stabilization for
    %   hyperbolic problems but may require smaller time steps compared
    %   to semi-Lagrangian methods for stability.
    %
    % See also:
    %   mdemat.custom.execution.MolScheme, mdemat.application.hyperbolic.SldgScheme

    properties (Constant)
        Name = 'UWDG' % Scheme name
    end

    properties
        Assembly % Upwind assembly
    end

    methods
        function obj = UwdgScheme(options)
            % UWDGSCHEME Construct an instance of UwdgScheme.
            %
            %   obj = UwdgScheme() creates an upwind DG scheme with default
            %   configuration.
            %
            %   obj = UwdgScheme(file=file) creates an upwind DG scheme and
            %   loads configuration from the specified @a filename.
            %
            %   obj = UwdgScheme(config=config) creates an upwind DG scheme
            %   with the specified @a config configuration.
            %
            %   obj = UwdgScheme(file=file, config=config) loads
            %   configuration from file and then overrides with struct
            %   values.
            
            arguments
                options.file {mustBeTextScalar} = ''
                options.config = struct()
                options.integrator = []
            end
            
            obj@mdemat.application.hyperbolic.AdvectionScheme(file=options.file, config=options.config,integrator=options.integrator);
            obj.Assembly = [];
            obj.completeConstruction('mdemat.application.hyperbolic.UwdgScheme');
        end

        function state = initialize(obj, state)
            % INITIALIZE Initialize the upwind scheme.
            %
            %   state = initialize(obj, state) sets up the upwind scheme by
            %   assembling the advection operator, fitting initial
            %   conditions, and preparing visualization components.
            
            arguments
                obj mdemat.application.hyperbolic.UwdgScheme
                state mdemat.custom.execution.SpatialState
            end

            state = obj.prepare(state);
            state.setDof('U',state.XDisc.fit(obj.Config.ic));
        end

        function state = prepare(obj,state)
            %PREPARE Rebuild numerical operators without resetting accepted data.
            arguments
                obj mdemat.application.hyperbolic.UwdgScheme
                state mdemat.custom.execution.SpatialState
            end
            state.bindTimeSource(@()obj.TDisc.Time.Now);
            obj.Velocity = mdemat.application.hyperbolic.internal.velocityVector(obj.Config.advection,state.XDisc.NDims);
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
            
            arguments
                obj mdemat.application.hyperbolic.UwdgScheme
                state mdemat.custom.execution.SpatialState
            end

            policy = mdemat.application.internal.configureTimeStep( ...
                obj.Config,state.XDisc,obj.TDisc,'uwdg',obj.Velocity);
            obj.setModelDerived('timeStepPolicy',policy);
        end

        function state = step(obj, state)
            % STEP Perform one time step.
            %
            %   state = step(obj, state) advances the solution by one time
            %   step using the upwind scheme. The method updates the
            %   solution history and applies the advection operator with
            %   appropriate boundary conditions.
            
            arguments
                obj mdemat.application.hyperbolic.UwdgScheme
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
            
            arguments
                obj mdemat.application.hyperbolic.UwdgScheme
                state mdemat.custom.execution.SpatialState
            end

            %< Advance timeline for next step
            obj.TDisc.advance();
        end

    end

    methods (Access = protected)
        function assembly=createAssembly(obj,space)
            assembly=mdemat.custom.dg.UpwindAssembly(space,obj.Config.bcType);
        end

        function obj = setup(obj)
            % SETUP Setup default configuration options for UWDG schemes.
            
            %< Call parent setup
            obj = setup@mdemat.application.hyperbolic.AdvectionScheme(obj);
            
            %< Add UWDG-specific required configuration options
            obj.addConfig('xBasisOrder', default=1, ...
                validator=@(x) isnumeric(x) && isscalar(x) && (x > 0));
            obj.addConfig('xBasisType', default='nodal', ...
                validator=@(x) (ischar(x) || isstring(x)) && ismember(lower(x), {'modal', 'nodal'}));
            obj.addConfig('xBasisPattern', default='Q', ...
                validator=@(x) (ischar(x) || isstring(x)) && ismember(upper(x), {'P', 'Q'}));
        end

        function obj = configure(obj)
            % CONFIGURE Generate UWDG-specific configuration
            % dependencies.
            
            %< Call parent configure
            obj = configure@mdemat.application.hyperbolic.AdvectionScheme(obj);

            %< Determine spatial discretization identifier
            xId = sprintf('%s%d', upper(obj.Name), obj.Config.xBasisOrder);
            obj.setDerived('xId', xId);

            %< Set plot title
            eId = obj.Config.eId;
            obj.setDerived('titlePrefix', sprintf('%s with %s', eId, xId));

        end

        function obj = setLinearTerm(obj, ~)
            % SETLINEARTERM Assemble linear operator sparse matrix.

            field = obj.Velocity;
            obj.L = -obj.Assembly.assembleMatrix(field);
        end

        function obj = setSourceTerm(obj, ~)
            % SETSOURCETERM Set up source term for boundary conditions.

            switch obj.Config.bcType
                case 'periodic'
                    obj.S = [];
                case 'dirichlet'
                    obj.S = @(U, t) obj.computeSourceTerm(U, t);
            end
        end

        function S = computeSourceTerm(obj, ~, t)
            % COMPUTESOURCETERM Compute source term for boundary
            % conditions.

            func = obj.Config.bc;
            field = obj.Velocity;
            direction = obj.Velocity;
            S = -obj.Assembly.assembleVector(field,direction, ...
                @(x) mdemat.application.internal.boundaryValues(func,x,t));
        end
    end
end