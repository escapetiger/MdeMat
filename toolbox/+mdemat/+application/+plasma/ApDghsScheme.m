classdef ApDghsScheme < mdemat.application.plasma.VlasovScheme
    % APDGHScheme Asymptotic preserving Discontinuous Galerkin Hermite
    % spectral method for Vlasov-Poisson-Fokker-Planck equations.
    %
    %   ApApDghsScheme implements an asymptotic preserving discontinuous
    %   Galerkin Hermite spectral method for solving
    %   Vlasov-Poisson-Fokker-Planck equations using discontinuous Galerkin
    %   spatial discretization and operator splitting temporal integration.
    %
    %   Optional high-mode multipliers are defined by hermiteFilter:
    %   Hou-Li is per-step; tc is an exponential damping semigroup;
    %   quasi-tc is the published step-dependent exponential policy.
    %   These numerical filters do not replace a physical collision model.
    %
    % See also:
    %   mdemat.application.plasma.VlasovScheme
    
    properties
        MultAmb % Assembly for multiplier
        xOpAAmb % Assembly for adjoint operators for A
        xOpBAmb % Assembly for adjoint operators for B
        SrcAmb % Assembly for source terms

        xOpA % adjoint operators for A
        xOpB % adjoint operators for B

        Poisson % Linear solver for the Poisson equation
        P
        A
        B
        C
        N
    end

    properties (SetAccess=private)
        Filter = [] % Immutable concrete modal method, prepared once.
    end

    properties (Constant)
        Name = 'APDGHS' % Scheme name
    end
    
    methods
        function obj = ApDghsScheme(varargin)
            obj@mdemat.application.plasma.VlasovScheme(varargin{:});
            obj.completeConstruction('mdemat.application.plasma.ApDghsScheme');
        end

        function state = initialize(obj, state)
            %INITIALIZE Fresh equilibrium coefficients, Poisson fields and history.
            arguments
                obj mdemat.application.plasma.ApDghsScheme
                state mdemat.application.plasma.ApHermiteState
            end
            % Keep the certified sparse-LU fill policy for the AP Hermite core.
            policy=struct('nnzTh',Inf,'condTh',Inf,'luPivotTolerance',[0.1,1e-8]);
            obj.TDisc.reset(linOpts=policy);
            state.setDof('D',state.XDisc.fit(obj.Config.ic,args={state.NVDofs}));
            state.setCoefficient('T0',obj.Config.T0);
            state.setCoefficient('rhoi',state.XDisc.fit(obj.Config.rhoi));
            state.setCoefficient('phiInf',state.XDisc.fit(obj.Config.phiInf));
            state.setCoefficient('rhoInf',state.XDisc.fit(obj.Config.rhoInf));
            state.setCoefficient('sqrtRhoInf',state.XDisc.fit(obj.Config.sqrtRhoInf));
            obj.prepare(state);
            obj.stepPoisson(state);
            state.updateHistory(obj.TDisc.Time.Now);
        end

        function state = prepare(obj,state)
            %PREPARE Rebind assemblies to restored coefficients, never refit them.
            % Accepted D/Psi/Q, T0/rhoi/equilibrium, history and the restored
            % integrator (including its linear policy) remain untouched.
            arguments
                obj mdemat.application.plasma.ApDghsScheme
                state mdemat.application.plasma.ApHermiteState
            end
            state.bindTimeSource(@()obj.TDisc.Time.Now);
            if obj.Config.useFilter&&isempty(obj.Filter),obj.Filter=obj.createFilter();end
            obj.Poisson=obj.createPoissonSolver();
            obj.xOpAAmb=mdemat.custom.dg.AdjointAssembly(state.XDisc,obj.Config.bcType,obj.Config.xOpAType);
            obj.xOpBAmb=mdemat.custom.dg.AdjointAssembly(state.XDisc,obj.Config.bcType,obj.Config.xOpBType);
            if isempty(state.XDisc.Element.Recipe)
                obj.MultAmb=@(varargin)mdemat.common.fem.multiplicationMatrix(state.XDisc,varargin{:});
            else
                obj.MultAmb=@(varargin)nativeMultiplier(state.XDisc,varargin{:});
            end
            obj.SrcAmb=@(varargin)mdemat.common.fem.projectField(state.XDisc,varargin{:});
            obj.setMassTerm(state);
            obj.setTransportTerm(state);
            % These are disposable coupled-stage caches, not accepted fields.
            obj.N=[];obj.F=[];obj.S=[];
        end

        function state = preStep(obj, state)
            % PRESTEP Preprocess operations before time step.
            %
            %   state = preStep(obj, state) performs preprocessing
            %   including time step size computation based on CFL condition
            %   or fixed time step size.
            
            arguments
                obj mdemat.application.plasma.ApDghsScheme
                state mdemat.application.plasma.ApHermiteState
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
            %   step using either Strang splitting or coupled IMEX scheme
            %   based on useSplitting configuration.

            arguments
                obj mdemat.application.plasma.ApDghsScheme
                state mdemat.application.plasma.ApHermiteState
            end

            dt = obj.TDisc.StepSize;

            if obj.IsSplitting
                if obj.TDisc.NFactors~=2,error('mdemat:plasma:SplitMethod','APDGHS requires two physical factors.');end
                obj.TDisc.step(fn={@linearizedFlow,@forceFlow},dt=dt);
            else
                % Coupled implicit scheme
                state = obj.stepCoupled(state, dt);
            end

            state = obj.applyDealiasingFilter(state);

            U = [state.Dofs.D, state.Dofs.Psi, state.Dofs.Q];
            obj.TDisc.add(U(:));
            function values=linearizedFlow(method,options)
                state=obj.stepLinearized(state,options.dt,method);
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
                obj mdemat.application.plasma.ApDghsScheme
                state mdemat.application.plasma.ApHermiteState
            end
            
            state.updateHistory(obj.TDisc.Time.Next);
            
            obj.TDisc.advance();
        end
        
    end
    
    methods
        function samples = samplePhysicalAssessment(obj,state,coarse,field,time)
            %SAMPLEPHYSICALASSESSMENT Physical F, including the AP equilibrium scale.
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

            % AP potential/field retain their own physical field identities.
            obj.addConfig('components', default=struct('D', [], 'Psi', [], 'Q', [], 'F', 1), ...
                validator=@(x) isstruct(x) && all(structfun(@(y) isempty(y) || ...
                    isnumeric(y) && isscalar(y) && y > 0, x)));

            obj.addConfig('epsilon', default=1, ...
                validator=@(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
            obj.addConfig('tau', default=Inf, ...
                validator=@(x) isnumeric(x) && isscalar(x) && x > 0);
            obj.addConfig('phiInf', default=@(x) zeros(1, size(x, 2)), ...
                validator=@(x) isa(x, 'function_handle'));
            obj.addConfig('rhoInf', default=@(x) ones(1, size(x, 2)), ...
                validator=@(x) isa(x, 'function_handle'));
            obj.addConfig('sqrtRhoInf', default=@(x) ones(1, size(x, 2)), ...
                validator=@(x) isa(x, 'function_handle'));
            obj.addConfig('EInf', default=@(x) zeros(1, size(x, 2)), ...
                validator=@(x) isa(x, 'function_handle'));
            obj.addConfig('ic', default=@(x, nh) [ones(1, size(x, 2)); zeros(nh-1, size(x, 2))], ...
                validator=@(x) isa(x, 'function_handle'));
            obj.addConfig('tSplitName', default='strang', ...
                validator=@mdemat.custom.execution.OdeScheme.validateSplitName);
            obj.addConfig('tOdeIntName', default={'sdirk2', 'sdirk2'}, ...
                validator=@mdemat.custom.execution.OdeScheme.validateOdeIntName);
            
            %< Add DGHS-specific required configuration options
            obj.addConfig('useSemiImplicit', default = true, ...
                validator = @(x) islogical(x) && isscalar(x));
            obj.addConfig('xBasisOrder', default = 1, ...
                validator = @(x) isnumeric(x) && isscalar(x) && (x > 0));
            obj.addConfig('xBasisType', default='nodal', ...
                validator=@(x) (ischar(x) || isstring(x)) && ismember(lower(x), {'nodal'}));
            obj.addConfig('xBasisPattern', default = 'Q', ...
                validator = @(x) (ischar(x) || isstring(x)) && ismember(upper(x), {'P', 'Q'}));
            obj.addConfig('xOpAType', default = {'', 'central'; 'central', ''}, ...
                validator = @(x) iscell(x) && isequal(size(x), [2, 2]));
            obj.addConfig('xOpBType', default = {'', 'right'; 'left', ''}, ...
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
            if ~isempty(obj.Config.tSplitName)
                assert(numel(names) == 2, 'mdemat:plasma:SplittingConfiguration', ...
                    'Split APDGHS requires exactly two factors.');
            end
            if ~isempty(obj.Config.tSplitName)
                assert(ismember(names{2}, {'be','sdirk2'}), ...
                    'mdemat:plasma:NonlinearTimeMethod', ...
                    'ApDghsScheme nonlinear factor supports {be,sdirk2} only.');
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
            
            epsilon = obj.Config.epsilon;
            nh = state.NVDofs;
            ng = state.NXDofs;
                
            if obj.IsSplitting
                obj.M{1} = speye(ng * nh) * epsilon;
            else
                obj.M = speye(ng * nh) * epsilon;
            end
        end
        
        function obj = setTransportTerm(obj, state)
            % SETTRANSPORTTERM Set up transport term operators.

            T0=state.Coefs.T0;if isempty(T0),T0=obj.Config.T0;end
            matD = obj.xOpAAmb.assemblePair(1);
            % sqrtRhoInf = state.Coefs.sqrtRhoInf;
            % rhs = 2 * T0 * matD{2, 1}{1} * sqrtRhoInf;            
            % f = @(x) reshape(state.XDisc.eval([], sqrtRhoInf), 1, []);
            % lhs = obj.MultAmb(f);
            % EInf = lhs \ rhs;
            EInf = obj.Config.EInf;
            matI = obj.MultAmb(EInf);
            obj.xOpA = cell(2, 2);
            obj.xOpA{1, 2} = -sqrt(T0) * matD{1, 2}{1} - matI ./ (2*sqrt(T0));
            obj.xOpA{2, 1} = +sqrt(T0) * matD{2, 1}{1} - matI ./ (2*sqrt(T0));
            obj.xOpA{1, 1} = +sqrt(T0) * matD{1, 1}{1};

            matD = obj.xOpBAmb.assemblePair(1);
            % sqrtRhoInf = state.Coefs.sqrtRhoInf;
            % rhs = 2 * T0 * matD{2, 1}{1} * sqrtRhoInf;
            % f = @(x) reshape(state.XDisc.eval([], sqrtRhoInf), 1, []);
            % lhs = obj.MultAmb(f);
            % EInf = lhs \ rhs;
            EInf = obj.Config.EInf;
            matI = obj.MultAmb(EInf);
            obj.xOpB = cell(2, 2);
            obj.xOpB{1, 2} = -sqrt(T0) * matD{1, 2}{1} - matI ./ (2*sqrt(T0));
            obj.xOpB{2, 1} = +sqrt(T0) * matD{2, 1}{1} - matI ./ (2*sqrt(T0));
            obj.xOpB{1, 1} = -sqrt(T0) * matD{1, 1}{1};
            
            %< Prestored weighted operators
            % T0=state.Coefs.T0;if isempty(T0),T0=obj.Config.T0;end
            % weight = obj.Config.sqrtRhoInf;
            % dWeight = obj.Config.dSqrtRhoInf;
            % D = obj.xOpAAmb.assemblePair(sqrt(T0), weight, dWeight=dWeight);
            % obj.xOpA = cell(2, 2);
            % obj.xOpA{1, 2} = D{1, 2}{1};
            % obj.xOpA{2, 1} = D{2, 1}{1};
            % obj.xOpA{1, 1} = D{1, 1}{1};

            %< Linear stage: free transport + collision
            obj.addLinearizedTransport(state);
        end

        function obj = addLinearizedTransport(obj, state)
            % ADDLINEARIZEDTRANSPORT Add linearized transport terms.
            
            nh = state.NVDofs;
            ng = state.NXDofs;
            
            if obj.IsSplitting
                obj.L{1} = repmat({sparse(ng, ng)}, nh, nh);
                obj.P{1} = [
                    repmat({sparse(ng, ng)}, nh, 2), repmat({sparse(ng, 1)}, nh, 1)];
                obj.A{1} = [
                    repmat({sparse(ng, ng)}, 2, nh); 
                    repmat({sparse(1, ng)}, 1, nh)];
                obj.B{1} = [
                    repmat({sparse(ng, ng)}, 2, 2), repmat({sparse(ng, 1)}, 2, 1);
                    repmat({sparse(1, ng)}, 1, 2), {sparse(1, 1)}];
                obj.C{1} = [
                    repmat({sparse(ng, 1)}, 2, 1); 
                    {sparse(1, 1)}];
                obj.addFreeTransport(state);
                obj.addPoissonCoulping(state);
                obj.addCollision(state);
                obj.L{1} = mdemat.common.linalg.block(obj.L{1});
                obj.A{1} = mdemat.common.linalg.block(obj.A{1});
                obj.B{1} = mdemat.common.linalg.block(obj.B{1});
                obj.C{1} = mdemat.common.linalg.block(obj.C{1});
                obj.P{1} = mdemat.common.linalg.block(obj.P{1});
            else
                obj.L = repmat({sparse(ng, ng)}, nh, nh);
                obj.P = [
                    repmat({sparse(ng, ng)}, nh, 2), repmat({sparse(ng, 1)}, nh, 1)];
                obj.A = [
                    repmat({sparse(ng, ng)}, 2, nh);
                    repmat({sparse(1, ng)}, 1, nh)];
                obj.B = [
                    repmat({sparse(ng, ng)}, 2, 2), repmat({sparse(ng, 1)}, 2, 1);
                    repmat({sparse(1, ng)}, 1, 2), {sparse(1, 1)}];
                obj.C = [
                    repmat({sparse(ng, 1)}, 2, 1);
                    {sparse(1, 1)}];
                obj.addFreeTransport(state);
                obj.addPoissonCoulping(state);
                obj.addCollision(state);
                obj.L = mdemat.common.linalg.block(obj.L);
                obj.A = mdemat.common.linalg.block(obj.A);
                obj.B = mdemat.common.linalg.block(obj.B);
                obj.C = mdemat.common.linalg.block(obj.C);
                obj.P = mdemat.common.linalg.block(obj.P);
            end
        end

        function obj = addFreeTransport(obj, state)
            % ADDFREETRANSPORT Add free transport terms.
            
            nh = state.NVDofs;
            
            if obj.IsSplitting
                obj.L{1}{1, 2} = obj.xOpA{1, 2};
                for k = 2:nh - 1
                    obj.L{1}{k, k - 1} = -sqrt(k-1) * obj.xOpA{2, 1};
                    obj.L{1}{k, k + 1} = sqrt(k) * obj.xOpA{1, 2};
                end
                obj.L{1}{nh, nh - 1} = -sqrt(nh - 1) * obj.xOpA{2, 1};
            else
                obj.L{1, 2} = obj.xOpA{1, 2};
                for k = 2:nh - 1
                    obj.L{k, k - 1} = -sqrt(k-1) * obj.xOpA{2, 1};
                    obj.L{k, k + 1} = sqrt(k) * obj.xOpA{1, 2};
                end
                obj.L{nh, nh - 1} = -sqrt(nh - 1) * obj.xOpA{2, 1};
            end
        end

        function obj = addPoissonCoulping(obj, state)
            % ADDELECTRIC Add linearized Poisson coupling term.
            ng = state.NXDofs;
            rhoInf = state.Coefs.rhoInf;
            T = obj.MultAmb(coefficientField(state.XDisc,rhoInf));
            [cv, ch] = obj.poissonGauge(state);

            if obj.IsSplitting
                obj.P{1}{2, 2} = T;
                obj.A{1}{1, 1} = -speye(ng);
                obj.B{1}{1, 1} = obj.xOpB{1, 1};
                obj.B{1}{1, 2} = -obj.xOpB{1, 2};
                obj.B{1}{2, 1} = obj.xOpB{2, 1};
                obj.B{1}{2, 2} = T;
                obj.B{1}{1, 3} = cv;
                obj.B{1}{3, 1} = ch.';
                obj.C{1}{1} = -state.Coefs.sqrtRhoInf;
            else
                obj.P{2, 2} = T;
                obj.A{1, 1} = -speye(ng);
                obj.B{1, 1} = obj.xOpB{1, 1};
                obj.B{1, 2} = -obj.xOpB{1, 2};
                obj.B{2, 1} = obj.xOpB{2, 1};
                obj.B{2, 2} = T;
                obj.B{1, 3} = cv;
                obj.B{3, 1} = ch.';
                obj.C{1} = -state.Coefs.sqrtRhoInf;
            end
        end
        
        function obj = addCollision(obj, state)
            % ADDCOLLISION Add collision terms.

            epsilon = obj.Config.epsilon;
            tau = obj.Config.tau;
            nh = state.NVDofs;
            T = obj.MultAmb(1);
            if obj.IsSplitting
                for k = 2:nh
                    obj.L{1}{k, k} = -(k - 1) * T * epsilon / tau;
                end
            else
                for k = 2:nh
                    obj.L{k, k} = -(k - 1) * T * epsilon / tau;
                end
            end
        end
       
        function obj = setPoissonLhs(obj, state)
            % SETPOISSONLHS Set left-hand side matrix for Poisson equation.

            if obj.Poisson.IsPrecomputed
                return;
            end

            ng = state.NXDofs;
            rhoInf = state.Coefs.rhoInf;
            T = obj.MultAmb(coefficientField(state.XDisc,rhoInf));
            
            [cv, ch] = obj.poissonGauge(state);
            lhs = [
                repmat({sparse(ng, ng)}, 2, 2), repmat({sparse(ng, 1)}, 2, 1);
                repmat({sparse(1, ng)}, 1, 2), {sparse(1, 1)}];
            lhs{1, 1} = obj.xOpB{1, 1};
            lhs{1, 2} = -obj.xOpB{1, 2};
            lhs{2, 1} = obj.xOpB{2, 1};
            lhs{2, 2} = T;
            lhs{1, 3} = cv;
            lhs{3, 1} = ch.';
            lhs = mdemat.common.linalg.block(lhs);
            obj.Poisson.setLhs(lhs);
            obj.Poisson.precompute();
        end
        
        function obj = setPoissonRhs(obj, state)
            % SETPOISSONRHS Set right-hand side vector for Poisson equation.

            ng = state.XDisc.NGlobalDofs;
            rhs = repmat({sparse(ng, 1)}, 2, 1);
            rhs{1} = state.Dofs.D(:, 1) - state.Coefs.sqrtRhoInf;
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
            state.Dofs.Psi = W(:, 1);
            state.Dofs.Q = W(:, 2);
        end
        
        function state = stepLinear(obj, state, dt)
            % STEPLINEAR Perform linear transport and collision step.

            nh = state.NVDofs;
            W0 = state.Dofs.D(:);
            
            if obj.IsSplitting
                tDisc = obj.TDisc.Factors{1};
                tDisc.update(W0);
                W = tDisc.step(dt=dt, L=obj.L{1}, M=obj.M{1});
            else
                tDisc = obj.TDisc;
                tDisc.update(W0);
                W = tDisc.step(dt=dt, ...
                    L = mdemat.common.linalg.block(obj.L), ...
                    M = mdemat.common.linalg.block(obj.M));
            end
            state.Dofs.D = reshape(W, [], nh);
        end

        function state = stepLinearized(obj, state, dt, method)
            % STEPLINEAR Perform linearized step.

            nh = state.NVDofs;
            W0 = [state.Dofs.D(:); state.Dofs.Psi(:); state.Dofs.Q(:); 0];
            
            if obj.IsSplitting
                if nargin<4,method=obj.TDisc.Factors{1};end
                tDisc=method;
                tDisc.update(W0);
                W = tDisc.step(dt=dt, ...
                    L=obj.L{1}, M=obj.M{1}, ...
                    P = obj.P{1}, A = obj.A{1}, B = obj.B{1}, C = obj.C{1});
            else
                tDisc = obj.TDisc;
                tDisc.update(W0);
                W = tDisc.step(dt=dt, ...
                    L = mdemat.common.linalg.block(obj.L), ...
                    M = obj.M, P = obj.P, A = obj.A, B = obj.B, C = obj.C);
            end
            W = reshape(W(1:end-1), [], nh+2);
            state.Dofs.D = W(:, 1:nh);
            state.Dofs.Psi = W(:, nh+1);
            state.Dofs.Q = W(:, nh+2);
        end
        
        function state = stepNonlinear(obj, state, dt, method, start)
            if nargin<4,method=obj.TDisc.Factors{2};end
            if nargin<5,start=method.Time.Now;end
            state=obj.stepFrozenForce(state,dt,method,start);
        end
    end

    methods (Access = protected)
        function [constant, weightedMean] = poissonGauge(obj, state)
            % POISSONGAUGE Physical mean of Psi/sqrt(rhoInf), not a
            % Euclidean inner product of mass-normalized coefficients.
            constant = obj.SrcAmb(@(x) ones(1, size(x, 2)));
            multiplier = obj.MultAmb( ...
                @(x) 1 ./ obj.Config.sqrtRhoInf(x));
            weightedMean = multiplier.' * state.XDisc.integrationWeights();
        end

        function state=stepFrozenForce(obj,state,dt,method,start)
            %STEPFROZENFORCE Affine Hermite force with fixed DInf and Q.
            % Only the physical lower-mode recurrence is model-specific;
            % common.ode composes stages and checks their original residual.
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
            D=state.Dofs.D;Q=state.Dofs.Q;sqrtRhoInf=state.Coefs.sqrtRhoInf;
            DInf=zeros(size(D),'like',D);DInf(:,1)=sqrtRhoInf;
            T=obj.MultAmb(coefficientField(state.XDisc,sqrtRhoInf.*Q));
            rates=sqrt(1:state.NVDofs-1)/obj.Config.epsilon;
            if isa(method,'mdemat.common.ode.OdeIntegrator')
                problem=struct('Rhs',@force,'SolveStage',@solveStage);
                state.Dofs.D=method.applySubflow(problem,D,start,dt,[]);
            else
                shape=size(D);rhs=@(values)reshape(force(start,reshape(values,shape)),[],1);
                solver=mdemat.application.plasma.HermiteForceStageSolver(T,rates,DInf);
                previous=method.setImplicitStageSolver(solver);
                stageSolverGuard=onCleanup(@()method.setImplicitStageSolver(previous));
                candidate=method.applySubflow(D(:),start,dt,M=speye(numel(D)),F=rhs);
                state.Dofs.D=reshape(candidate,shape);clear stageSolverGuard
            end
            function value=force(~,values)
                value=zeros(size(values),'like',values);
                value(:,2:end)=(T*(values(:,1:end-1)-DInf(:,1:end-1))).*rates;
            end
            function values=solveStage(~,alpha,base,~)
                values=solveHermiteStage(T,rates,DInf,alpha,base);
            end
        end
    end

    methods (Access = protected)

        function state = stepCoupled(obj, state, dt)
            % STEPCOUPLED Perform coupled step with fixed-point iteration.
            %
            %   state = stepCoupled(obj, state, dt) performs a coupled
            %   time step using fixed-point iteration to solve the nonlinear
            %   system arising from implicit coupling. Only computes the
            %   time step integration once per iteration.

            if obj.IsSplitting, return; end

            nh = state.NVDofs;
            W0 = [state.Dofs.D(:); state.Dofs.Psi(:); state.Dofs.Q(:); 0];
            tDisc = obj.TDisc;
            tDisc.update(W0);

            if obj.IsFullyImplicit && obj.Config.useSemiImplicit
                obj.updatePoissonCoupling(state);
                
                W = tDisc.step(dt=dt, ...
                    L = obj.L + obj.N, S = obj.S, ...
                    M = obj.M, P = obj.P, A = obj.A, B = obj.B, C = obj.C);    
            elseif obj.IsImex
                obj.updatePoissonCoupling(state);
                
                FFn = @(W) obj.assembleF(state, W);

                W = tDisc.step(dt=dt, ...
                    L = obj.L, F = FFn, ...
                    M = obj.M, P = obj.P, A = obj.A, B = obj.B, C = obj.C);    
            else
                LFn = @(W) obj.assembleL(state, W);
                SFn = @(W) obj.assembleS(state, W);

                W = tDisc.step(dt=dt, ...
                    L = LFn, S = SFn, ...
                    M = obj.M, P = obj.P, A = obj.A, B = obj.B, C = obj.C);
            end

            W = reshape(W(1:end-1), [], nh+2);
            state.Dofs.D = W(:, 1:nh);
            state.Dofs.Psi = W(:, nh+1);
            state.Dofs.Q = W(:, nh+2);
        end

        function obj = updatePoissonCoupling(obj, state)
            nh = state.NVDofs;
            ng = state.NXDofs;

            Q = state.Dofs.Q;
            
            obj.N = repmat({sparse(ng, ng)}, nh, nh);
            sqrtRhoInf = state.Coefs.sqrtRhoInf;
            Tn = obj.MultAmb(sqrtRhoInf .* Q);
            for k = 2:nh
                obj.N{k, k-1} = sqrt(k-1) * Tn;
            end
            obj.N = mdemat.common.linalg.block(obj.N);

            obj.S = repmat({sparse(ng, 1)}, nh, 1);
            rhoInf = state.Coefs.rhoInf;
            obj.S{2} = -rhoInf .* Q;
            obj.S = mdemat.common.linalg.block(obj.S);
        end

        function L = assembleL(obj, state, W)
            nh = state.NVDofs;
            ng = state.NXDofs;

            Q = W((ng*(nh+1)+1):(ng*(nh+2)));

            obj.N = repmat({sparse(ng, ng)}, nh, nh);
            sqrtRhoInf = state.Coefs.sqrtRhoInf;
            Tn = obj.MultAmb(sqrtRhoInf .* Q);
            for k = 2:nh
                obj.N{k, k-1} = sqrt(k-1) * Tn;
            end
            L = obj.L + mdemat.common.linalg.block(obj.N);
        end

        function S = assembleS(obj, state, W)
            nh = state.NVDofs;
            ng = state.NXDofs;

            obj.S = repmat({sparse(ng, 1)}, nh, 1);
            Q = W((ng*(nh+1)+1):(ng*(nh+2)));
            rhoInf = state.Coefs.rhoInf;
            obj.S{2} = -rhoInf .* Q;
            S = mdemat.common.linalg.block(obj.S);
        end

        function F = assembleF(obj, state, W)
            nh = state.NVDofs;
            ng = state.NXDofs;

            D = reshape(W(1:ng*nh), [], nh);
            Q = state.Dofs.Q;

            obj.F = repmat({sparse(ng, 1)}, nh, 1);
            sqrtRhoInf = state.Coefs.sqrtRhoInf;
            rhoInf = state.Coefs.rhoInf;
            Tn = obj.MultAmb(sqrtRhoInf .* Q);
            for k = 2:nh
                obj.F{k} = sqrt(k-1) * Tn * D(:, k-1);
            end
            obj.F{2} = obj.F{2} - rhoInf .* Q;
            F = mdemat.common.linalg.block(obj.F);
        end

        function state = applyDealiasingFilter(obj, state)
            % APPLYDEALIASINGFILTER Apply dealiasing filter to Hermite
            % coefficients.
            %
            %   state = applyDealiasingFilter(obj, state) applies the specified
            %   dealiasing filter to the Hermite coefficient matrix in state to reduce
            %   aliasing errors in spectral computations.

            if ~obj.Config.useFilter
                return;
            end

            state.Dofs.D = obj.filter(state.Dofs.D);
        end
    
        function D = filter(obj, D, k)
            % FILTER Filter function.

            nh = size(D, 2);
            
            if nargin < 3, k = 1:nh; end

            dt = obj.TDisc.StepSize;
            if isempty(obj.Filter),obj.Filter=obj.createFilter();end
            sigma=obj.Filter.weights(nh,dt,modes=k);
            D(:, k) = D(:, k) .* sigma;
        end
    end
    methods (Access=protected)

        function value=captureMethodWorkspace(obj)
            value=struct('Parent',captureMethodWorkspace@mdemat.application.plasma.VlasovScheme(obj));
            value.xOpA=obj.xOpA;
            value.xOpB=obj.xOpB;
            value.P=obj.P;
            value.A=obj.A;
            value.B=obj.B;
            value.C=obj.C;
            value.N=obj.N;
            value.Filter=obj.Filter;
            value.Poisson=obj.Poisson;
            value.PoissonWorkspace=[];
            if ~isempty(obj.Poisson),value.PoissonWorkspace=obj.Poisson.captureWorkspace();end
        end
        function restoreMethodWorkspace(obj,value)
            restoreMethodWorkspace@mdemat.application.plasma.VlasovScheme(obj,value.Parent);
            obj.xOpA=value.xOpA;
            obj.xOpB=value.xOpB;
            obj.P=value.P;
            obj.A=value.A;
            obj.B=value.B;
            obj.C=value.C;
            obj.N=value.N;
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
                cutoff=obj.Config.dealiasingCutoff,timeScale=obj.Config.epsilon);
        end
    end

end
