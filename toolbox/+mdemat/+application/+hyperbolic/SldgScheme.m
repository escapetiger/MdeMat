classdef SldgScheme < mdemat.application.hyperbolic.AdvectionScheme
    % SLDGSCHEME Semi-Lagrangian discontinuous Galerkin scheme.
    %
    %   SldgScheme implements a Semi-Lagrangian discontinuous Galerkin (SLDG)
    %   method for solving advection equations. The method combines characteristic
    %   transport with a conservative discontinuous Galerkin L2 projection.
    %
    %   The method integrates each destination/upstream cell intersection,
    %   preserving DG jumps and cell mass. Uniform Cartesian tensor elements
    %   use reference-cell clipping; other Cartesian elements use sorted-axis
    %   rectangular overlaps, and affine simplices use convex pieces.
    %   Boundary values are evaluated at
    %   the first inflow intersection and its actual characteristic time.
    %
    %   The semi-Lagrangian approach allows for larger time steps compared
    %   to traditional Eulerian methods, making it computationally
    %   efficient for advection-dominated flows.
    %
    % See Also:
    %   mdemat.custom.execution.OdeScheme, mdemat.application.hyperbolic.UwdgScheme

    properties (Constant)
        Name = 'SLDG' % Scheme name
    end

    properties
        Assembly % Semi-Lagrangian assembly
    end

    methods
        function obj = SldgScheme(options)
            % SEMILAGRANGIANSCHEME Construct an instance of SemiLagrangianScheme.
            %
            %   obj = SemiLagrangianScheme() creates a semi-Lagrangian scheme
            %   with default configuration.
            %
            %   obj = SemiLagrangianScheme(file=file) creates a semi-Lagrangian
            %   scheme and loads configuration from the specified @a filename.
            %
            %   obj = SemiLagrangianScheme(config=config) creates a
            %   semi-Lagrangian scheme with the specified @a config
            %   configuration.
            
            arguments
                options.file {mustBeTextScalar} = ''
                options.config = struct()
                options.integrator = []
            end
            
            obj@mdemat.application.hyperbolic.AdvectionScheme(file=options.file, config=options.config,integrator=options.integrator);
            obj.Assembly = [];
            obj.completeConstruction('mdemat.application.hyperbolic.SldgScheme');
        end

        function state = initialize(obj, state)
            % INITIALIZE Initialize the SL scheme.
            %
            %   state = initialize(obj, state) sets up the semi-Lagrangian
            %   discontinuous Galerkin scheme by configuring finite element
            %   data, assembling the advection operator, fitting initial
            %   conditions, and preparing visualization components.
            
            arguments
                obj mdemat.application.hyperbolic.SldgScheme
                state mdemat.custom.execution.SpatialState
            end

            state = obj.prepare(state);
            state.setDof('U',state.XDisc.fit(obj.Config.ic));
        end

        function state = prepare(obj,state)
            %PREPARE Rebuild numerical operators without resetting accepted data.
            arguments
                obj mdemat.application.hyperbolic.SldgScheme
                state mdemat.custom.execution.SpatialState
            end
            state.bindTimeSource(@()obj.TDisc.Time.Now);
            obj.Velocity = mdemat.application.hyperbolic.internal.velocityVector(obj.Config.advection,state.XDisc.NDims);
            obj.Assembly=obj.createAssembly(state.XDisc);
            obj.setMassTerm(state);
        end

        function state = preStep(obj, state)
            % PRESTEP Preprocess operations before time step.
            %
            %   state = preStep(obj, state) performs preprocessing
            %   including time step size computation based on CFL condition
            %   and coefficient updates for multi-step methods.
            
            arguments
                obj mdemat.application.hyperbolic.SldgScheme
                state mdemat.custom.execution.SpatialState
            end

            policy = mdemat.application.internal.configureTimeStep( ...
                obj.Config,state.XDisc,obj.TDisc,'sldg',obj.Velocity);
            obj.setModelDerived('timeStepPolicy',policy);
        end


        function state = step(obj, state)
            % STEP Perform one semi-Lagrangian time step.
            %
            %   state = step(obj, state) advances the solution by one time
            %   step using the semi-Lagrangian transport operator. The
            %   method updates the solution history and applies the
            %   characteristic-based transport with appropriate boundary
            %   condition.
            
            arguments
                obj mdemat.application.hyperbolic.SldgScheme
                state mdemat.custom.execution.SpatialState
            end

            %< Update ODE integrator with current solution
            obj.TDisc.update(state.Dofs.U);

            %< Perform ODE integration step
            state.Dofs.U = obj.TDisc.step(M=obj.M);
        end

        function state = postStep(obj, state)
            % POSTSTEP Postprocess operations after time step.
            %
            %   state = postStep(obj, state) performs postprocessing
            %   including visualization updates and timeline advancement
            %   for the next integration step.
            
            arguments
                obj mdemat.application.hyperbolic.SldgScheme
                state mdemat.custom.execution.SpatialState
            end

            %< Advance timeline for next step
            obj.TDisc.advance();
        end

    end

    methods (Access = protected)
        function assembly=createAssembly(obj,space)
            assembly=mdemat.custom.sldg.SemiLagrangianAssembly(space,obj.Config.bcType);
        end
 
        function obj = setup(obj)
            % SETUP Setup default configuration options for SLDG schemes.

            %< Call parent setup
            obj = setup@mdemat.application.hyperbolic.AdvectionScheme(obj);

            %< Add SLDG-specific required configuration options
            obj.addConfig('xBasisOrder', default=1, ...
                validator=@(x) isnumeric(x) && isscalar(x) && (x > 0));
            obj.addConfig('xBasisType', default='nodal', ...
                validator=@(x) (ischar(x) || isstring(x)) && ismember(lower(x), {'modal', 'nodal'}));
            obj.addConfig('xBasisPattern', default='Q', ...
                validator=@(x) (ischar(x) || isstring(x)) && ismember(upper(x), {'P', 'Q'}));
        end

        function obj = configure(obj)
            % CONFIGURE Generate SLDG-specific configuration dependencies.

            %< Call parent configure
            obj = configure@mdemat.application.hyperbolic.AdvectionScheme(obj);

            %< Determine spatial discretization identifier
            xId = sprintf('%s%d', upper(obj.Name), obj.Config.xBasisOrder);
            obj.setDerived('xId', xId);

            %< Set plot title
            eId = obj.Config.eId;
            obj.setDerived('titlePrefix', sprintf('%s with %s', eId, xId));

        end

        function obj = setMassTerm(obj, ~)
            % SETMASSTERM Set up mass term.

            obj.M = mdemat.custom.sldg.transferEquation(@(tBegin,tEnd)obj.computeM(tBegin,tEnd));
        end

        function [V, M] = computeM(obj, tBegin, tEnd)
            % COMPUTEM Compute mass term.

            field = obj.Velocity;
            
            obj.Assembly.reset();

            if nargout >= 2
                M = obj.Assembly.assembleMatrix(field, tBegin, tEnd);
            end

            if nargout >= 1
                V = [];
                if strcmpi(obj.Config.bcType, 'dirichlet')
                    if tBegin == tEnd, return; end
                    V = obj.Assembly.assembleVector(field,tBegin,tEnd, ...
                        @(x,varargin) mdemat.application.internal.boundaryValues(obj.Config.bc,x,varargin{end}));
                end
            end
        end
    end
end
