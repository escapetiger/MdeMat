classdef DghsScheme < mdemat.application.plasma.VlasovScheme
    % DGHScheme Discontinuous Galerkin Hermite spectral method for
    % Vlasov-Poisson equations.
    %
    %   DghsScheme implements a discontinuous Galerkin Hermite spectral
    %   method for solving Vlasov-Poisson-Fokker-Planck equations using
    %   discontinuous Galerkin spatial discretization and operator
    %   splitting temporal integration.
    %
    %   Optional high-mode multipliers are defined by hermiteFilter:
    %   Hou-Li is per-step; tc is an exponential damping semigroup;
    %   quasi-tc is the published step-dependent exponential policy.
    %   These numerical filters do not replace a physical collision model.
    %
    % See also:
    %   mdemat.application.plasma.VlasovScheme
    
    properties
        Multiplier % Assembly for multipliers
        Adjoint % Assembly for adjoint operators
        Source % Assembly for source terms

        Dual % Dual operators
        
        Poisson % Linear solver for the Poisson equation
    end
    
    properties (SetAccess=private)
        Filter = [] % Immutable concrete modal method, prepared once.
    end

    properties (Constant)
        Name = 'DGHS' % Scheme name
    end
    
    methods
        function obj = DghsScheme(varargin)
            obj@mdemat.application.plasma.VlasovScheme(varargin{:});
            obj.completeConstruction('mdemat.application.plasma.DghsScheme');
        end

        function state = initialize(obj, state)
            %INITIALIZE Fresh coefficients, physical Poisson state and history.
            arguments
                obj mdemat.application.plasma.DghsScheme
                state mdemat.application.plasma.HermiteState
            end
            obj.TDisc.reset(linOpts=struct('nnzTh',Inf,'condTh',Inf));
            state.setDof('D',state.XDisc.fit(obj.Config.ic,args={state.NVDofs}));
            state.setCoefficient('T0',obj.Config.T0);
            state.setCoefficient('rhoi',state.XDisc.fit(obj.Config.rhoi));
            obj.prepare(state);
            obj.stepPoisson(state);
            state.updateHistory(obj.TDisc.Time.Now);
        end

        function state = prepare(obj,state)
            %PREPARE Rebuild disposable operators without changing accepted data.
            % No initial fitting, Poisson field solve, history append, or
            % clock reset is permitted on this restoration path.
            arguments
                obj mdemat.application.plasma.DghsScheme
                state mdemat.application.plasma.HermiteState
            end
            state.bindTimeSource(@()obj.TDisc.Time.Now);
            if obj.Config.useFilter&&isempty(obj.Filter),obj.Filter=obj.createFilter();end
            obj.Poisson=obj.createPoissonSolver();
            obj.Adjoint=mdemat.custom.dg.AdjointAssembly(state.XDisc,obj.Config.bcType,obj.Config.xPenaltyType);
            if isempty(state.XDisc.Element.Recipe)
                obj.Multiplier=@(varargin)mdemat.common.fem.multiplicationMatrix(state.XDisc,varargin{:});
            else
                obj.Multiplier=@(varargin)nativeMultiplier(state.XDisc,varargin{:});
            end
            obj.Source=@(varargin)mdemat.common.fem.projectField(state.XDisc,varargin{:});
            obj.setMassTerm(state);
            obj.setTransportTerm(state);
        end

        function state = preStep(obj, state)
            % PRESTEP Preprocess operations before time step.
            %
            %   state = preStep(obj, state) performs preprocessing
            %   including time step size computation based on CFL condition
            %   or fixed time step size.
            
            arguments
                obj mdemat.application.plasma.DghsScheme
                state mdemat.application.plasma.HermiteState
            end
            
            if obj.hasConfig('cfl') && ~isempty(obj.Config.cfl)
                h = state.XDisc.Mesh.computeMeasure();
                obj.TDisc.setTimeStep(h = h, C = obj.Config.cfl, p = 1);
            end
            
            if obj.hasConfig('dt') && ~isempty(obj.Config.dt)
                obj.TDisc.setTimeStep(dt = obj.Config.dt);
            end
        end
        
        function state = step(obj, state)
            % STEP Perform one DG Hermite spectral time step.
            %
            %   state = step(obj, state) advances the solution by one time
            %   step using the DG Hermite spectral method with Strang
            %   splitting.
            
            arguments
                obj mdemat.application.plasma.DghsScheme
                state mdemat.application.plasma.HermiteState
            end
            
            dt = obj.TDisc.StepSize;

            if ~isa(obj.TDisc,'mdemat.common.splitting.SeparableIntegrator')||obj.TDisc.NFactors~=2
                error('mdemat:plasma:SplitMethod','DGHS requires an actual two-factor composition.');
            end
            % The actual root method owns order, epochs and substep lengths.
            % These callbacks only supply the two physical flow actions.
            obj.TDisc.step(fn={@linearFlow,@forceFlow},dt=dt);

            state = obj.applyDealiasingFilter(state);

            state = obj.stepPoisson(state);

            U = [state.Dofs.D, state.Dofs.P, state.Dofs.E];
            obj.TDisc.add(U(:));
            function values=linearFlow(method,options)
                state=obj.stepLinear(state,options.dt,method);
                values=state.Dofs.D(:);
            end
            function values=forceFlow(method,options)
                state=obj.stepNonlinear(state,options.dt,method,options.startTime);
                values=state.Dofs.D(:);
            end
        end
        
        function state = postStep(obj, state)
            % POSTSTEP Postprocess operations after time step.
            %
            %   state = postStep(obj, state) performs postprocessing
            %   including visualization updates and timeline advancement.
            
            arguments
                obj mdemat.application.plasma.DghsScheme
                state mdemat.application.plasma.HermiteState
            end
            
            state.updateHistory(obj.TDisc.Time.Next);
            
            obj.TDisc.advance();
        end
        
    end
    
    methods
        function samples = samplePhysicalAssessment(obj,state,coarse,field,time)
            %SAMPLEPHYSICALASSESSMENT Physical F on explicit truncated dx dv measure.
            samples = mdemat.application.plasma.assessmentSamples(obj,state,coarse,field,time);
        end
        function fields = samplePlotFields(obj, state, plan)
            fields = samplePlotFields@mdemat.custom.execution.MolScheme(obj, state, plan);
            physical = mdemat.application.plasma.plotDistribution(state, plan, ...
                obj.Observation.Plot.Components, obj.Config.vBBox);
            names = fieldnames(physical);
            for index = 1:numel(names), fields.(names{index}) = physical.(names{index}); end
        end
        function fields = samplePlotReferences(obj, state, plan, time)
            exacts = obj.Observation.Plot.Exacts;
            spatial = exacts;
            for name = {'F','Distance'}
                if isfield(spatial,name{1}),spatial=rmfield(spatial,name{1});end
            end
            fields = mdemat.custom.execution.plotReferenceFields(state.XDisc, spatial, ...
                obj.Observation.Plot.Components, plan, time);
            if isfield(exacts,'F') && isfield(obj.Observation.Plot.Components,'F')
                physical = mdemat.application.plasma.plotDistribution(state,plan, ...
                    struct('F',1),obj.Config.vBBox,reference=exacts.F,time=time);
                fields.F = physical.F;
            end
        end
    end

    methods (Access = protected)
        function obj = setup(obj)
            % SETUP Setup default configuration options for DGHS schemes.
            
            %< Call parent setup
            obj = setup@mdemat.application.plasma.VlasovScheme(obj);

            obj.addConfig('epsilon', default=1, ...
                validator=@(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
            obj.addConfig('tau0', default=Inf, ...
                validator=@(x) isnumeric(x) && isscalar(x) && x > 0);
            obj.addConfig('ic', default=@(x, nh) [ones(1, size(x, 2)); zeros(nh-1, size(x, 2))], ...
                validator=@(x) isa(x, 'function_handle'));
            obj.addConfig('tSplitName', default='strang', ...
                validator=@mdemat.custom.execution.OdeScheme.validateSplitName);
            obj.addConfig('tOdeIntName', default={'sdirk2', 'sdirk2'}, ...
                validator=@mdemat.custom.execution.OdeScheme.validateOdeIntName);
            
            %< Add DGHS-specific required configuration options
            obj.addConfig('xBasisOrder', default = 1, ...
                validator = @(x) isnumeric(x) && isscalar(x) && (x > 0));
            obj.addConfig('xBasisType', default='nodal', ...
                validator=@(x) (ischar(x) || isstring(x)) && ismember(lower(x), {'modal', 'nodal'}));
            obj.addConfig('xBasisPattern', default = 'Q', ...
                validator = @(x) (ischar(x) || isstring(x)) && ismember(upper(x), {'P', 'Q'}));
            obj.addConfig('xPenaltyType', default = {'', 'right'; 'left', ''}, ...
                validator = @(x) iscell(x) && isequal(size(x), [2, 2]));
            obj.addConfig('vBBox', default = [-6, 6], ...
                validator = @(x) isnumeric(x) && isvector(x) && mod(length(x), 2) == 0);
            obj.addConfig('nh', default = 3, ...
                validator = @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 2 && fix(x) == x);
            obj.addConfig('useFilter', default = false, ...
                validator = @(x) islogical(x) && isscalar(x));
            obj.addConfig('dealiasingType', default = 'hou-li', ...
                validator = @(x) (ischar(x) || isstring(x)) && ismember(lower(x), {'hou-li', 'tc', 'quasi-tc'}));
            obj.addConfig('dealiasingBeta', default = 36, ...
                validator = @(x) isnumeric(x) && isscalar(x) && (x > 0));
            obj.addConfig('dealiasingGamma', default = 36, ...
                validator = @(x) isnumeric(x) && isscalar(x) && (x > 0));
            obj.addConfig('dealiasingCutoff', default = 2/3, ...
                validator = @(x) isnumeric(x) && isscalar(x) && (x > 0) && (x <= 1));
        end
        
        function obj = configure(obj)
            % CONFIGURE Generate DGHS-specific configuration dependencies.
            
            %< Call parent configure
            obj = configure@mdemat.application.plasma.VlasovScheme(obj);

            names = obj.Config.tOdeIntName;
            assert(~isempty(obj.Config.tSplitName) && numel(names) == 2, ...
                'mdemat:plasma:SplittingConfiguration', ...
                'DGHS requires exactly two factors with lie_trotter or strang splitting.');
            if ~isempty(obj.Config.tSplitName)
                assert(ismember(names{2}, {'be','imp','sdirk2'}), ...
                    'mdemat:plasma:NonlinearTimeMethod', ...
                    'DghsScheme nonlinear factor supports {be,imp,sdirk2} only.');
            end

            
            %< Determine spatial discretization identifier
            xId = sprintf('%s%d', upper(obj.Name), obj.Config.xBasisOrder);
            vId = sprintf('H%d', obj.Config.nh);
            obj.setDerived('xId', xId);
            obj.setDerived('vId', vId);
            obj.setDerived('sId', sprintf('%s%s', xId, vId));
            
            %< Set plot title
            eId = obj.Config.eId;
            obj.setDerived('titlePrefix', sprintf('%s with %s', eId, obj.Config.sId));
            
        end

    end
    
    methods (Access = protected)
        function obj = setMassTerm(obj, state)
            % SETMASSTERM Set up mass term matrices.
            
            nh = state.NVDofs;
            ng = state.NXDofs;
            obj.M{1} = speye(ng * nh) * obj.Config.epsilon;
        end
        
        function obj = setTransportTerm(obj, state)
            % SETTRANSPORTTERM Set up transport term operators.
            
            %< Prestored operators
            D = obj.Adjoint.assemblePair(1);
            obj.Dual = cell(2, 2);
            obj.Dual{1, 2} = -D{1, 2}{1};
            obj.Dual{2, 1} = D{2, 1}{1};
            obj.Dual{1, 1} = -D{1, 1}{1};
            
            %< Linear stage: free transport + collision
            obj.addLinearizedTransport(state);
        end

        function obj = addLinearizedTransport(obj, state)
            % ADDLINEARIZEDTRANSPORT Add linearized transport terms.
            
            nh = state.NVDofs;
            ng = state.NXDofs;
            
            obj.L{1} = repmat({sparse(ng, ng)}, nh, nh);
            obj.addFreeTransport(state);
            obj.addCollision(state);
            obj.L{1} = mdemat.common.linalg.block(obj.L{1});
        end
        
        function obj = addFreeTransport(obj, state)
            % ADDFREETRANSPORT Add free transport terms.
            
            nh = state.NVDofs;
            
            T0=state.Coefs.T0;if isempty(T0),T0=obj.Config.T0;end
            obj.L{1}{1, 2} = sqrt(T0) * obj.Dual{1, 2};
            for k = 2:nh - 1
                obj.L{1}{k, k - 1} = -sqrt(k-1) * sqrt(T0) *  obj.Dual{2, 1};
                obj.L{1}{k, k + 1} = sqrt(k) * sqrt(T0) *  obj.Dual{1, 2};
            end
            obj.L{1}{nh, nh - 1} = -sqrt(nh - 1) * sqrt(T0) *  obj.Dual{2, 1};
        end
        
        function obj = addCollision(obj, state)
            % ADDCOLLISION Add collision terms.

            nh = state.NVDofs;
            T = obj.Multiplier(1);
            for k = 2:nh
                obj.L{1}{k, k} = -(k - 1) * T / obj.Config.tau0;
            end
        end

        function obj = setPoissonLhs(obj, state)
            % SETPOISSONLHS Set left-hand side matrix for Poisson equation.

            if obj.Poisson.IsPrecomputed
                return;
            end

            ng = state.NXDofs;
            lhs = repmat({sparse(ng, ng)}, 2, 2);
            lhs{1, 1} = obj.Dual{1, 1};
            lhs{1, 2} = -obj.Dual{1, 2};
            lhs{2, 1} = obj.Dual{2, 1};
            lhs{2, 2} = speye(ng, ng);
            lhs = mdemat.common.linalg.block(lhs);
            c = obj.Source(@(x) ones(1, size(x, 2)));
            ell = state.XDisc.integrationWeights();
            c = [c; sparse(ng, 1)];
            ell = [ell; sparse(ng, 1)];
            lhs = [lhs, c; ell.', 0];
            obj.Poisson.setLhs(lhs);
            obj.Poisson.precompute();
        end
        
        function obj = setPoissonRhs(obj, state)
            % SETPOISSONRHS Set right-hand side vector for Poisson equation.

            ng = state.XDisc.NGlobalDofs;
            rhs = repmat({sparse(ng, 1)}, 2, 1);
            rhs{1} = state.Dofs.D(:, 1) - state.Coefs.rhoi;
            rhs = vertcat(rhs{:});
            rhs = [rhs; 0];
            obj.Poisson.setRhs(rhs);
        end
        
        function state = stepPoisson(obj, state)
            % STEPPOISSON Solve Poisson equation for potential and its
            % derivative.

            obj.setPoissonLhs(state);
            obj.setPoissonRhs(state);
            W = obj.Poisson.solve();
            W = reshape(W(1:end-1), [], 2);
            state.Dofs.P = W(:, 1);
            state.Dofs.E = W(:, 2);
        end
        
        function state = stepLinear(obj, state, dt, method)
            % STEPLINEAR Perform linear transport and collision step.

            nh = state.NVDofs;
            if nargin<4,method=obj.TDisc.Factors{1};end
            tDisc=method;
            W0 = state.Dofs.D(:);
            tDisc.update(W0);
            W = tDisc.step(L=obj.L{1}, M=obj.M{1}, dt=dt);
            state.Dofs.D = reshape(W, [], nh);
        end
        
        function state = stepNonlinear(obj, state, dt, method, start)
            % Freeze the recovered electric field for this physical subflow.
            state=obj.stepPoisson(state);
            if nargin<4,method=obj.TDisc.Factors{2};end
            if nargin<5,start=method.Time.Now;end
            state=obj.stepFrozenForce(state,dt,method,start);
        end
    end

    methods (Access = protected)
        function state=stepFrozenForce(obj,state,dt,method,start)
            %STEPFROZENFORCE dD_k/dt=r_k*T*D_(k-1), with frozen physical T.
            % ODE owns the tableau. This model only supplies its lower-mode
            % action and exact triangular solution Y-alpha*F(Y)=base.
            arguments
                obj
                state
                dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
                method (1,1)
                start (1,1) double {mustBeReal,mustBeFinite}=0
            end
            supported=isa(method,'mdemat.common.dae.structured.ExrkIntegrator')|| ...
                isa(method,'mdemat.common.dae.structured.DirkIntegrator')|| ...
                isa(method,'mdemat.common.dae.structured.FeIntegrator')|| ...
                isa(method,'mdemat.common.dae.structured.BeIntegrator')|| ...
                isa(method,'mdemat.common.ode.ExrkIntegrator')||isa(method,'mdemat.common.ode.DirkIntegrator');
            if ~supported,error('mdemat:plasma:UnsupportedForceFlow','Use one actual ERK/DIRK force method.');end
            D=state.Dofs.D;E=state.Dofs.E;
            T=obj.Multiplier(coefficientField(state.XDisc,E));
            T0=state.Coefs.T0;if isempty(T0),T0=obj.Config.T0;end
            rates=sqrt(1:state.NVDofs-1)/(sqrt(T0)*obj.Config.epsilon);
            if isa(method,'mdemat.common.ode.OdeIntegrator')
                problem=struct('Rhs',@force,'SolveStage',@solveStage);
                state.Dofs.D=method.applySubflow(problem,D,start,dt,[]);
            else
                shape=size(D);rhs=@(values)reshape(force(start,reshape(values,shape)),[],1);
                solver=mdemat.application.plasma.HermiteForceStageSolver(T,rates,zeros(size(D),'like',D));
                previous=method.setImplicitStageSolver(solver);
                stageSolverGuard=onCleanup(@()method.setImplicitStageSolver(previous));
                candidate=method.applySubflow(D(:),start,dt,M=speye(numel(D)),F=rhs);
                state.Dofs.D=reshape(candidate,shape);clear stageSolverGuard
            end
            function value=force(~,values)
                value=zeros(size(values),'like',values);
                value(:,2:end)=(T*values(:,1:end-1)).*rates;
            end
            function values=solveStage(~,alpha,base,~)
                values=solveHermiteStage(T,rates,[],alpha,base);
            end
        end
    end

    methods (Access = protected)

        function state = applyDealiasingFilter(obj, state)
            % APPLYDEALIASINGFILTER Apply dealiasing filter to Hermite coefficients.
            %
            %   state = applyDealiasingFilter(obj, state) applies the specified
            %   dealiasing filter to the Hermite coefficient matrix in state to reduce
            %   aliasing errors in spectral computations.

            if ~obj.Config.useFilter
                return;
            end

            nh = state.NVDofs;
            dt = obj.TDisc.StepSize;
            if isempty(obj.Filter),obj.Filter=obj.createFilter();end
            sigma=obj.Filter.weights(nh,dt);
            state.Dofs.D = state.Dofs.D .* sigma;
        end
    end
    methods (Access=protected)

        function value=captureMethodWorkspace(obj)
            value=struct('Parent',captureMethodWorkspace@mdemat.application.plasma.VlasovScheme(obj));
            value.Dual=obj.Dual;
            value.Filter=obj.Filter;
            value.Poisson=obj.Poisson;
            value.PoissonWorkspace=[];
            if ~isempty(obj.Poisson),value.PoissonWorkspace=obj.Poisson.captureWorkspace();end
        end
        function restoreMethodWorkspace(obj,value)
            restoreMethodWorkspace@mdemat.application.plasma.VlasovScheme(obj,value.Parent);
            obj.Dual=value.Dual;
            obj.Filter=value.Filter;
            obj.Poisson=value.Poisson;
            if ~isempty(obj.Poisson),obj.Poisson.restoreWorkspace(value.PoissonWorkspace);end
        end
        function solver=createPoissonSolver(~)
            solver=mdemat.common.linalg.DirectSolver();
        end
        function filter=createFilter(obj)
            filter=mdemat.common.spm.createModalFilter(string(obj.Config.dealiasingType), ...
                beta=obj.Config.dealiasingBeta,gamma=obj.Config.dealiasingGamma, ...
                cutoff=obj.Config.dealiasingCutoff,timeScale=1);
        end
    end

end
