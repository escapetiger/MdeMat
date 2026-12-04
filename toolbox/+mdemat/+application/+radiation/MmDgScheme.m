classdef MmDgScheme < mdemat.application.radiation.RadiationScheme
    % MMDGSCHEME MMDG scheme for linear kinetic equations.
    %
    %   MmDgScheme implements the macro-micro discontinuous Galerkin scheme
    %   for multiscale linear kinetic equations. This scheme uses
    %   macro-micro decomposition f = u + g where u is the macroscopic
    %   component and g is the microscopic component.
    %
    % See also:
    %   mdemat.application.radiation.RadiationScheme, mdemat.application.radiation.MacroMicroState

    properties
        Pattern % Kinetic pattern

        AdjAmb % Adjoint assembly
        MultAmb % Multiplier assembly
        SrcAmb % Source assembly
        UwAmb % Upwind assembly

        Dual % Dual operators
    end

    properties (Constant)
        Name = 'MMDG' % Scheme name
    end

    methods
        function obj = MmDgScheme(varargin)
            obj@mdemat.application.radiation.RadiationScheme(varargin{:});
            obj.completeConstruction('mdemat.application.radiation.MmDgScheme');
        end

        function source=displayReferenceSource(obj)
            source=displayReferenceSource@mdemat.application.radiation.RadiationScheme(obj);
            % Preserve the actual CLI's explicitly selected F columns, not
            % every angular direction merely because it exists in the menu.
            source.FinalFields=source.Fields;source.FinalDirections=[];
            if isfield(obj.Observation.Plot.Components,'F')
                source.FinalDirections=obj.Observation.Plot.Components.F;
            end
        end

        function fields=displayReferenceFields(obj)
            fields=displayReferenceFields@mdemat.application.radiation.RadiationScheme(obj);
            if isa(obj.Config.exact,'function_handle')&&any(strcmp(struct2cell(obj.Observation.Plot.DatasetTypes),'exact'))
                fields=union(fields,["Density","Distribution"],'stable');
            end
        end

        function answer=sampleDisplayReference(obj,request)
            % Reference f is evaluated at one native physical velocity, or
            % contracted by one retained angular rule. No phase-space tensor
            % or new PDE solve is constructed for a preview.
            if ~ismember(request.Field,["Density","Distribution"])
                answer=sampleDisplayReference@mdemat.application.radiation.RadiationScheme(obj,request);return;
            end
            answer=[];state=request.State;
            if ~isa(obj.Config.exact,'function_handle')|| ...
                    ~isa(state,'mdemat.application.radiation.MacroMicroState')||isempty(request.Samples),return;end
            X=request.Samples.Coordinates;
            if request.Field=="Distribution"
                if ~isempty(state.VDisc.Rhs),space=state.VDisc.Rhs;V=state.VRhsNodes;
                else,space=state.VDisc.Lhs;V=state.VLhsNodes;end
                assert(request.Index<=size(V,2)&& ...
                    isequaln(request.Velocity,space.Projection.Nodes(:,request.Index)), ...
                    'mdemat:radiation:ReferenceVelocity','A reference slice must use the selected native velocity chart.');
                values=evaluatePhysicalReference(obj.Config.exact,X,V(:,request.Index),request.Time);
                answer=struct('Values',values,'Label',"解析分布参考（所选原生方向）",'Kind',"analytic");
            else
                if size(state.VRhsNodes,2)>=size(state.VLhsNodes,2)
                    V=state.VRhsNodes;weights=state.VRhsWeights;
                else
                    V=state.VLhsNodes;weights=state.VLhsWeights;
                end
                values=zeros(1,size(X,2));
                for k=1:size(V,2)
                    values=values+weights(k)*evaluatePhysicalReference(obj.Config.exact,X,V(:,k),request.Time);
                end
                answer=struct('Values',values,'Label',"解析分布的角向求积参考",'Kind',"quadrature");
            end
        end

        function state = initialize(obj, state)
            %INITIALIZE Assign fresh physical values once, then prepare kernels.
            % Resume calls prepare directly: no initial fit, scaling mutation,
            % history append or integrator reset belongs to that path.
            arguments
                obj mdemat.application.radiation.MmDgScheme
                state mdemat.application.radiation.MacroMicroState
            end
            obj.validateRepresentation(state);
            %< Set up linear solver options
            obj.TDisc.reset();

            %< The same physical layout is derived before checkpoint restore.
            state=obj.initializeLayout(state);

            initial = obj.Config.ic;
            if isnumeric(initial) && ~isempty(initial)
                value = initial;
                initial = @(x, v, varargin) value*ones(1, size(x, 2));
            end
            assert(isa(initial, 'function_handle'), ...
                'MdeMat:Radiation:MissingInitialCondition', ...
                'Provide an initial kinetic function or scalar value.');
            %< Set initial condition
            state.setDof('U', state.macroFit(initial));
            state.setDof('G', state.microFit(initial));
            state.kineticReconstruct();

            %< Set scattering coefficients
            if ~isempty(obj.Config.scattering)
                state.setCoefficient('CS', state.XDisc.fit(obj.Config.scattering));
            end

            %< Set absorption coefficients
            if ~isempty(obj.Config.absorption)
                state.setCoefficient('CA', state.XDisc.fit(obj.Config.absorption));
            end

            state=obj.prepare(state);
            state.updateHistory(obj.TDisc.Time.Now);
        end

        function state = prepare(obj, state)
            %PREPARE Rebuild numerical kernels from an accepted physical state.
            % Accepted coefficients, sum-space weights, clock and histories are
            % authoritative and remain unchanged. Only method-owned operators,
            % source scratch and reference observation closures are rebuilt.
            arguments
                obj mdemat.application.radiation.MmDgScheme
                state mdemat.application.radiation.MacroMicroState
            end
            state.bindTimeSource(@()obj.TDisc.Time.Now);
            obj.validateRepresentation(state);
            obj.setFreeTransport(state);
            obj.setScaling(state);
            if isnumeric(obj.Config.source) && ~isempty(obj.Config.source)
                value = obj.Config.source;
                assert(isscalar(value) && isfinite(value), 'MdeMat:Radiation:InvalidSource', ...
                    'A numeric kinetic source must be a finite scalar.');
                obj.setModelDerived('kineticSource', @(x, v, varargin) value*ones(1, size(x, 2)));
            else
                obj.setModelDerived('kineticSource', obj.Config.source);
            end

            %< Assembly for adjoint operators
            obj.AdjAmb = mdemat.custom.dg.AdjointAssembly( ...
                state.XDisc, obj.Config.bcType, obj.Config.xPenaltyType);

            %< Assembly for multipliers
            obj.MultAmb = @(varargin) mdemat.common.fem.multiplicationMatrix(state.XDisc,varargin{:});

            %< Assembly for source
            obj.SrcAmb = @(varargin) mdemat.common.fem.projectField(state.XDisc,varargin{:});

            %< Assembly for upwind fluxes
            obj.UwAmb = mdemat.custom.dg.UpwindAssembly( ...
                state.XDisc, obj.Config.bcType);

            %< Assemble precomputed operators

            %< Set mass term
            obj.setMassTerm(state);

            %< Set linear term
            obj.setLinearTerm(state);

            %< Set source term
            obj.setSourceTerm(state);

            % Physical reference reconstruction is explicitly owned by radiation.
            if isa(obj.Config.exact, 'function_handle')
                exact = struct( ...
                    'U', @(x,varargin) state.macroFEval(obj.Config.exact,'x',x,varargin{:}).', ...
                    'G', @(x,varargin) state.microFEval(obj.Config.exact,'x',x,varargin{:}).', ...
                    'F', @(x,varargin) state.kineticFEval(obj.Config.exact,'x',x,varargin{:}).');
                obj.setModelObservation('plot', struct('Exacts', exact));
                obj.setModelObservation('analysis', struct('Exacts', exact));
            end

        end

        function state = preStep(obj, state)
            % PRESTEP Preprocess operations before time step.
            %
            %   state = preStep(obj, state) performs preprocessing
            %   including time step size computation based on CFL
            %   condition.

            arguments
                obj mdemat.application.radiation.MmDgScheme
                state mdemat.application.radiation.MacroMicroState
            end

            if obj.hasConfig('cfl') && ~isempty(obj.Config.cfl)
                h = state.XDisc.Mesh.computeMeasure();
                obj.TDisc.setTimeStep(h=h, C=obj.Config.cfl, p=1);
            end

            if obj.hasConfig('dt') && ~isempty(obj.Config.dt)
                obj.TDisc.setTimeStep(dt=obj.Config.dt);
            end
        end

        function state = step(obj, state)
            % STEP Perform one macro-micro time step.
            %
            %   state = step(obj, state) advances the solution by one time
            %   step using the orthogonal implicit integrator method.

            arguments
                obj mdemat.application.radiation.MmDgScheme
                state mdemat.application.radiation.MacroMicroState
            end

            m = state.NVMacroDofs;
            n = state.NVMicroDofs;

            if m > 0 && n == 0
                W0 = state.Dofs.U(:);
            elseif m == 0 && n > 0
                W0 = state.Dofs.G(:);
            else
                W0 = [state.Dofs.U(:); state.Dofs.G(:)];
            end
            obj.TDisc.update(W0);

            if ~isempty(obj.F)
                % The compiled action retains the same unsplit RK/BDF residual.
                W = obj.TDisc.step(F=obj.F, S=obj.S, M=obj.M);
            else
                W = obj.TDisc.step(L=obj.L, S=obj.S, M=obj.M);
            end

            if m > 0 && n == 0
                state.Dofs.U = reshape(W, [], m);
            elseif m == 0 && n > 0
                state.Dofs.G = reshape(W, [], n);
            else
                W = reshape(W, [], m+n);
                state.Dofs.U = W(:, 1:m);
                state.Dofs.G = W(:, m+1:m+n);
            end

            %< Apply filter if enabled
            if obj.Config.useFilter && m > 0
                state = obj.applyFilter(state);
            end

            %< Apply positivity limiter if enabled
            if obj.Config.usePositivityLimiter && m > 0
                state = obj.applyPositivityLimiter(state);
            end

            %< Reconstruct distribution
            state.kineticReconstruct();
        end

        function state = postStep(obj, state)
            % POSTSTEP Postprocess operations after time step.
            %
            %   state = postStep(obj, state) performs postprocessing
            %   including timeline advancement.

            arguments
                obj mdemat.application.radiation.MmDgScheme
                state mdemat.application.radiation.MacroMicroState
            end

            state.updateHistory(obj.TDisc.Time.Next);
            obj.TDisc.advance();
        end

    end

    methods (Access = protected)
        function keys=nonModelConfigurationKeys(obj)
            keys=[nonModelConfigurationKeys@mdemat.application.radiation.RadiationScheme(obj),{'linearAssemblyMaxBytes'}];
        end

        function state=initializeLayout(obj,state)
            % Configuration-derived layout, never accepted solution/history.
            state.setDecomposition(obj.Config.decomposition);
            state.setScaling(obj.Config.epsilon);
        end
        function state=prepareCheckpointState(obj,state)
            state=obj.initializeLayout(state);
        end

        function obj = setup(obj)
            % SETUP Setup default configuration options for macro-micro
            % schemes.

            %< Call parent setup
            obj = setup@mdemat.application.radiation.RadiationScheme(obj);

            %< Add MMDG-specific required configuration options
            % Representation policy uses a conservative DG/COO support estimate, not process peak.
            obj.addConfig('linearAssemblyMaxBytes', default=2^30, ...
                validator=@(value) isnumeric(value) && isreal(value) && ...
                    isscalar(value) && isfinite(value) && value > 0);
            obj.addConfig('xBasisOrder', default=1, ...
                validator=@(x) isnumeric(x) && isscalar(x) && (x > 0));
            obj.addConfig('xBasisType', default='nodal', ...
                validator=@(x) (ischar(x) || isstring(x)) && ...
                    ismember(lower(x), {'modal', 'nodal'}));
            obj.addConfig('xBasisPattern', default='Q', ...
                validator=@(x) (ischar(x) || isstring(x)) && ...
                    ismember(upper(x), {'P', 'Q'}));
            obj.addConfig('xPenaltyType', default={'', 'right'; 'left', ''}, ...
                validator=@(x) iscell(x) && isequal(size(x), [2, 2]));
            obj.addConfig('decomposition', default='', ...
                validator=@(x) (ischar(x) || isstring(x)) && ...
                    ismember(lower(x), {'', 'partial', 'full'}));
            obj.addConfig('timeScale', default=0, ...
                validator=@(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x));
            obj.addConfig('scatteringScale', default=0, ...
                validator=@(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x));
            obj.addConfig('absorptionScale', default=0, ...
                validator=@(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x));
            obj.addConfig('nu', default=0, ...
                validator=@(x) isnumeric(x) && isscalar(x) && (x >= 0));
            obj.addConfig('nv', default=0, ...
                validator=@(x) isnumeric(x));

            %< Add positivity limiter configuration options
            obj.addConfig('usePositivityLimiter', default=false, ...
                validator=@(x) islogical(x) || isnumeric(x));
            obj.addConfig('positivityLimiterType', default='zhang_shu', ...
                validator=@(x) (ischar(x) || isstring(x)) && ...
                    ismember(lower(x), {'cutoff', 'zhang_shu'}));

            %< Add filter configuration options
            obj.addConfig('useFilter', default=false, ...
                validator=@(x) islogical(x) || isnumeric(x));
            obj.addConfig('filterType', default='rot', ...
                validator=@(x) (ischar(x) || isstring(x)) && ...
                    ismember(lower(x), {'rot', 'exp', ''}));
            obj.addConfig('filterStrength', default=0.1, ...
                validator=@(x) isnumeric(x) && isscalar(x) && (x > 0) && (x <= 1));
            obj.addConfig('filterOrder', default=4, ...
                validator=@(x) isnumeric(x) && isscalar(x) && (x > 0));
            obj.addConfig('filterCutoff', default=0, ...
                validator=@(x) isnumeric(x) && isscalar(x) && (x >= 0) && (x <= 1));
            obj.addConfig('filterCollisionRate', default=0, ...
                validator=@(x) isnumeric(x) && isscalar(x) && (x >= 0));
        end

        function obj = configure(obj)
            % CONFIGURE Generate macro-micro specific configuration dependencies.

            %< Call parent configure
            obj = configure@mdemat.application.radiation.RadiationScheme(obj);

            %< Determine velocity discretization parameters
            nDims = obj.Config.nDims;
            vDimReduction = obj.Config.vDimReduction;
            if obj.Config.nu > 0
                if nDims == 1 && strcmpi(vDimReduction, 'topology')
                    obj.setDerived('M', obj.Config.nu);
                elseif nDims == 1 && strcmpi(vDimReduction, 'symmetry')
                    obj.setDerived('M', obj.Config.nu);
                elseif nDims == 2 && strcmpi(vDimReduction, 'topology')
                    obj.setDerived('M', 2 * obj.Config.nu - 1);
                else
                    obj.setDerived('M', obj.Config.nu^2);
                end
            else
                obj.setDerived('M', 0);
            end
            obj.setDerived('N', prod(obj.Config.nv));

            %< Determine spatial discretization identifier
            xId = sprintf('%s%d', upper(obj.Name), obj.Config.xBasisOrder);
            vId = sprintf('P%dS%d', obj.Config.M, obj.Config.N);
            obj.setDerived('xId', xId);
            obj.setDerived('vId', vId);
            obj.setDerived('sId', sprintf('%s%s', xId, vId));

            %< Set plot title
            eId = obj.Config.eId;
            obj.setDerived('titlePrefix', sprintf('%s with %s', eId, obj.Config.sId));

        end

    end

    methods (Access = protected)
        function validateRepresentation(~, state)
            % Validate the real macro metric/native-node microscopic contract.
            % The retained transport kernels act on real orthonormal
            % macro modes and native microscopic ordinate values. State and
            % record reconstruction supports broader metrics and bases.
            m = state.NVMacroDofs;
            n = state.NVMicroDofs;
            if m > 0
                element = state.VDisc.Lhs;
                mass = element.Mass;
                tolerance = 256*eps(class(mass))*max(1, m);
                if ~isequal(size(mass), [m, m]) || ~allfinite(mass) || ...
                        norm(mass-speye(m), 'inf') > tolerance
                    error('mdemat:radiation:UnsupportedMacroMetric', ...
                        ['MmDg requires an identity macro Gram matrix; ', ...
                        'general-metric states remain available for data reconstruction.']);
                end
                values = element.Projection.Values;
                if any(imag(values) ~= 0, 'all')
                    error('mdemat:radiation:UnsupportedComplexAngularBasis', ...
                        'MmDg requires real macro angular basis samples.');
                end
                if n > 0
                    values = element.Basis.eval(state.VDisc.Rhs.Projection.Nodes);
                    if any(imag(values) ~= 0, 'all')
                        error('mdemat:radiation:UnsupportedComplexAngularBasis', ...
                            'MmDg requires real macro basis samples at microscopic nodes.');
                    end
                end
            end
            if n > 0
                element = state.VDisc.Rhs;
                values = element.Projection.Values;
                tolerance = 256*eps(class(values))*max(1, n);
                if ~strcmp(element.RepresentationType, 'nodal') || ...
                        element.Projection.NPoints ~= n || ~isequal(size(values), [n, n]) || ...
                        ~allfinite(values) || norm(values-speye(n), 'inf') > tolerance
                    error('mdemat:radiation:UnsupportedMicroRepresentation', ...
                        ['MmDg requires one native cardinal nodal mode per ', ...
                        'microscopic quadrature point.']);
                end
            end

        end

        function obj = setFreeTransport(obj, state)
            % SETFREETRANSPORT Set up free transport operators.

            tol = 1e-13;
            m = state.NVMacroDofs;
            n = state.NVMicroDofs;
            nxd = state.NXDims;
            compatibility = struct('Defined',false,'Compatible',false, ...
                'Closure','macroOnly','GramError',NaN,'GramTolerance',NaN, ...
                'TransportMomentErrors',NaN(1,nxd), ...
                'TransportMomentTolerances',NaN(1,nxd), ...
                'MacroModes',m,'MicroModes',n, ...
                'Scope','Compiled quadrature observations; no universal stability or accuracy certificate.');

            if m > 0 && n == 0
                EU = state.VLhsBasisValues.';
                VU = state.VLhsNodes;
                WU = diag(state.VLhsWeights);
                T = zeros(m, m, nxd);
                for d = 1:nxd
                    VUd = diag(VU(d, :));
                    T(:, :, d) = EU.' * WU * VUd * EU;
                end
            elseif m == 0 && n > 0
                compatibility.Closure = 'microOnly';
                VG = state.VRhsNodes;
                T = zeros(n, n, nxd);
                for d = 1:nxd
                    VGd = diag(VG(d, :));
                    T(:, :, d) = VGd;
                end
            else
                vG = state.VDisc.Rhs.Projection.Nodes;
                BL = state.VDisc.Lhs.Basis;
                EU = state.VLhsBasisValues.';
                EG = BL.eval(vG).';
                VU = state.VLhsNodes;
                VG = state.VRhsNodes;
                WU = diag(state.VLhsWeights);
                M = BL.Rhs.eval(vG).^2;
                WG = diag(state.VRhsWeights(:) ./ M(:));
                L = state.Levels(1:m);
                S = ones(1, m);
                S(L+1 < max(L)+1) = 0;
                S = diag(S);
                nativeGram = EG.' * WG * EG;
                toleranceFactor = 128*eps(class(nativeGram))*max([1,m,n,size(EU,1)]);
                compatibility.Defined = true;
                compatibility.GramError = norm(nativeGram-eye(m),'fro');
                compatibility.GramTolerance = toleranceFactor*max(1,norm(nativeGram,'fro'));
                compatibility.TransportMomentErrors = zeros(1,nxd);
                compatibility.TransportMomentTolerances = zeros(1,nxd);
                T = zeros(m+n, m+n, nxd);
                for d = 1:nxd
                    VUd = diag(VU(d, :));
                    VGd = diag(VG(d, :));
                    TUUd = EU.' * WU * VUd * EU;
                    TUGd = EG.' * WG * VGd;
                    nativeTransport = TUGd * EG;
                    compatibility.TransportMomentErrors(d) = norm(nativeTransport-TUUd,'fro');
                    compatibility.TransportMomentTolerances(d) = toleranceFactor* ...
                        max([1,norm(nativeTransport,'fro'),norm(TUUd,'fro')]);
                    T(1:m, 1:m, d) = TUUd;
                    T(1:m, m+1:m+n, d) = S * TUGd;
                    T(m+1:m+n, 1:m, d) = (VGd * EG - EG * TUUd);
                    T(m+1:m+n, m+1:m+n, d) = (VGd - EG * TUGd);
                end
                compatibility.Compatible = compatibility.GramError<=compatibility.GramTolerance && ...
                    all(compatibility.TransportMomentErrors<=compatibility.TransportMomentTolerances);
                if compatibility.Compatible
                    % The complete projected upwind flux includes |v|
                    % viscosity. Its low macro moments must also be removed.
                    compatibility.Closure = 'fullProjection';
                else
                    % Preserve the retained highest-degree algebraic model
                    % for nonconforming rules; EG*P is not a projection here.
                    % This model carries no full micro-orthogonality claim.
                    compatibility.Closure = 'highestDegree';
                    for d = 1:nxd
                        VGd = diag(VG(d,:));
                        T(m+1:m+n,m+1:m+n,d) = VGd-EG*S*(EG.'*WG*VGd);
                    end
                end
            end
            T(abs(T) < tol) = 0;
            obj.Pattern.freeTransport = T;
            obj.Pattern.angularCompatibility = compatibility;
        end

        function obj = setScaling(obj, state)
            % SETSCALING Set up scaling weights based on epsilon.

            m = state.NVMacroDofs;
            n = state.NVMicroDofs;
            epsilon = obj.Config.epsilon;

            sct = obj.Config.timeScale;
            scs = obj.Config.scatteringScale;
            sca = obj.Config.absorptionScale;

            if m > 0
                scm = state.Decomposition(1:m);
            else
                scm = [];
            end

            if n > 0
                scn = state.Decomposition(m+1);
            else
                scn = [];
            end

            if m > 0 && n == 0
                sc = scm;
            elseif m == 0 && n > 0
                sc = repmat(scn, 1, n);
            else
                sc = [scm, repmat(scn, 1, n)];
            end
            S1 = sct + sc(:);
            S2 = repmat(sc, length(sc), 1);
            S2(all(obj.Pattern.freeTransport == 0, 3)) = inf;
            S3 = inf(length(sc), 1);
            if ~isempty(scs)
                if m > 0
                    S3(2:end) = scs + sc(2:end);
                else
                    S3 = scs + sc(:);
                end
            end
            S4 = inf(length(sc), 1);
            if ~isempty(sca), S4 = sca + sc(:); end
            S = [S1, S2, S3, S4];
            % Structural absence is independent of the numeric exponent.
            % In particular epsilon>1 must never evaluate an absent +Inf
            % power and then multiply its infinity by zero.
            active = true(size(S));
            active(:,2:m+n+1) = any(obj.Pattern.freeTransport~=0,3);
            active(:,m+n+2) = ~isempty(scs);
            if m>0,active(1,m+n+2) = false;end
            active(:,m+n+3) = ~isempty(sca);
            if any(isnan(S(active)) | S(active)==-Inf)
                error('mdemat:radiation:InvalidScalingExponent', ...
                    'Active scale exponents must not contain NaN or negative infinity.');
            end
            minimum = min(S,[],2);
            if any(~isfinite(minimum))
                error('mdemat:radiation:InvalidScalingExponent', ...
                    'Each scale row needs a finite normalization exponent.');
            end
            normalized = S-minimum;
            if any(isnan(normalized(active)) | normalized(active)<0)
                error('mdemat:radiation:InvalidScalingExponent', ...
                    'Normalized active exponents must be nonnegative and not NaN.');
            end
            % A positive-infinite difference of finite exponents may express
            % a range limit. Its active power is still evaluated: zero for
            % epsilon<1, one at epsilon=1, and an explicit overflow for >1.
            scaling = zeros(size(S));
            scaling(active) = epsilon.^normalized(active);
            if any(~isfinite(scaling(:,1)) | scaling(:,1)<=0)
                error('mdemat:radiation:UnrepresentableMassScaling', ...
                    'Every active mass scale must be finite and strictly positive.');
            end
            if ~allfinite(scaling(active))
                error('mdemat:radiation:UnrepresentableScaling', ...
                    'An active normalized scale exceeds floating-point range.');
            end
            obj.Pattern.scaling = scaling;
        end

        function obj = setMassTerm(obj, state)
            % SETMASSTERM Assemble mass matrix for macro-micro scheme.

            m = state.NVMacroDofs;
            n = state.NVMicroDofs;
            ng = state.XDisc.NGlobalDofs;
            PS = obj.Pattern.scaling;
            obj.M = cell(m + n, m + n);
            for i = 1:(m + n)
                obj.M{i, i} = speye(ng, ng) * PS(i, 1);
            end
            obj.M = mdemat.common.linalg.block(obj.M);
        end

        function obj = setLinearTerm(obj, state)
            % SETLINEARTERM Compile the same physical operator within policy.
            nxd = state.NXDims;
            obj.Dual = obj.AdjAmb.assemblePair(eye(nxd));
            m = state.NVMacroDofs;
            n = state.NVMicroDofs;
            ng = state.NXDofs;
            obj.F = []; % No earlier refinement's action survives a rebuild.
            estimate = linearStorageEstimate(state, obj.Pattern, ...
                ~isempty(obj.Config.scattering), ~isempty(obj.Config.absorption));
            effectiveBytes = min(obj.Config.linearAssemblyMaxBytes, 2^30);
            estimate.DeclaredPolicyBytes = obj.Config.linearAssemblyMaxBytes;
            estimate.EffectiveConstructionBytes = effectiveBytes;
            obj.Pattern.linearStorage = estimate;
            useAction = estimate.EstimatedCooBytes > effectiveBytes;
            if useAction && ~(obj.IsFullyImplicit || ...
                    isa(obj.TDisc, 'mdemat.common.dae.structured.FeIntegrator') || ...
                    isa(obj.TDisc, 'mdemat.common.dae.structured.ExrkIntegrator'))
                error('mdemat:radiation:UnsupportedBlockAction', ...
                    ['The linear assembly exceeds its storage policy; ', ...
                    'unit-field action preserves unsplit explicit RK/BE/BDF/DIRK, ', ...
                    'but cannot silently change IMEX or split partitions.']);
            end
            obj.L = cell(m+n, m+n);
            obj.addFreeTransport(state, useAction);
            collision = obj.addCollision(state, useAction);
            if ~useAction
                obj.L = mdemat.common.linalg.block(obj.L, MaxBytes=effectiveBytes);
                obj.Pattern.linearStorage.Representation = 'assembled';
                return;
            end
            compiled = compileUnitFieldData(obj.L, obj.Pattern.freeTransport, ...
                obj.Pattern.scaling, state.VRhsNodes, obj.UwAmb, collision, m, n, ng);
            obj.Pattern.linearStorage.Representation = 'unitFieldAction';
            obj.Pattern.linearStorage.CompiledPayload = unitFieldPayload(compiled);
            % L is genuinely omitted from the ODE decomposition. The complete
            % linear action is F; a partial cell is never exposed as full L.
            obj.L = [];
            obj.F = makeUnitFieldAction(compiled);
        end

        function obj = addFreeTransport(obj, state, skipMicro)
            % ADDFREETRANSPORT Assemble free transport part of linear
            % operator.

            if nargin < 3, skipMicro = false; end
            nxd = state.NXDims;
            m = state.NVMacroDofs;
            n = state.NVMicroDofs;
            ng = state.XDisc.NGlobalDofs;
            PFT = obj.Pattern.freeTransport;
            PS = obj.Pattern.scaling;

            %< Macro-macro transport
            for i = 1:m
                for j = 1:m
                    a = squeeze(PFT(i, j, :));
                    if all(a == 0)
                        obj.L{i, j} = sparse(ng, ng);
                        continue;
                    end
                    if i < j
                        D = sparse(ng, ng);
                        for d = 1:nxd
                            if a(d) == 0, continue; end
                            D = D + a(d) * obj.Dual{1, 2}{d};
                        end
                        if ~isempty(obj.Config.bc) && ~isempty(obj.Config.xPenaltyType{1, 1})
                            %< Jump term
                            Dj = sparse(ng, ng);
                            for d = 1:nxd
                                if a(d) == 0, continue; end
                                Dj = Dj - a(d) * obj.Dual{1, 1}{d};
                            end
                            obj.L{i, i} = obj.L{i, i} - Dj * PS(i, 1+j);
                        end
                    else
                        D = sparse(ng, ng);
                        for d = 1:nxd
                            if a(d) == 0, continue; end
                            D = D + a(d) * obj.Dual{2, 1}{d};
                        end
                    end
                    obj.L{i, j} = - D * PS(i, 1+j);
                end
            end

            %< Macro-micro transport
            for i = 1:m
                for j = 1:n
                    a = squeeze(PFT(i, m+j, :));
                    if all(a == 0)
                        obj.L{i, m+j} = sparse(ng, ng);
                        continue;
                    end
                    D = sparse(ng, ng);
                    for d = 1:nxd
                        if a(d) == 0, continue; end
                        D = D + a(d) * obj.Dual{1, 2}{d};
                    end
                    obj.L{i, m+j} = -D * PS(i, 1+m+j);

                    if ~isempty(obj.Config.bc) && ~isempty(obj.Config.xPenaltyType{1, 1})
                        %< Jump term
                        Dj = sparse(ng, ng);
                        if mod(state.Levels(i), 2) == 0
                            aa = squeeze(PFT(m+j, i, :));
                            for d = 1:nxd
                                if a(d) == 0 || aa(d) == 0, continue; end
                                Dj = Dj - aa(d) * a(d) * obj.Dual{1, 1}{d};
                            end
                        else
                            for d = 1:nxd
                                if a(d) == 0, continue; end
                                Dj = Dj - a(d) * obj.Dual{1, 1}{d};
                            end
                        end
                        obj.L{i, i} = obj.L{i, i} - Dj * PS(i, 1+m+j);
                    end
                end
            end

            %< Micro-macro transport
            for i = 1:n
                for j = 1:m
                    a = squeeze(PFT(m + i, j, :));
                    if all(a == 0)
                        obj.L{m + i, j} = sparse(ng, ng);
                        continue;
                    end
                    D = sparse(ng, ng);
                    for d = 1:nxd
                        if a(d) == 0, continue; end
                        D = D + a(d) * obj.Dual{2, 1}{d};
                    end
                    obj.L{m + i, j} = -D * PS(m+i, 1+j);
                end
            end

            %< Micro-micro transport. Large action compiles unit fields
            % instead; do not first allocate all n-by-n physical GG blocks.
            if skipMicro, return; end
            VG = state.VRhsNodes;
            for i = 1:n
                for j = 1:n
                    a = squeeze(PFT(m + i, m + j, :));
                    if all(a == 0)
                        obj.L{m + i, m + j} = sparse(ng, ng);
                        continue;
                    end
                    D = obj.UwAmb.assembleMatrix(a, VG(:, j));
                    obj.L{m + i, m + j} = - D * PS(m+i, 1+m+j);
                end
            end
        end

        function collision = addCollision(obj, state, skipMicro)
            % ADDCOLLISION Assemble each configured coefficient exactly once.
            if nargin < 3, skipMicro = false; end
            m = state.NVMacroDofs;
            n = state.NVMicroDofs;
            PS = obj.Pattern.scaling;
            rows = 1:m+n;
            if skipMicro, rows = 1:m; end
            collision = struct('Scattering', [], 'Absorption', [], 'IsotropicWeights', []);
            if ~isempty(obj.Config.scattering)
                C = obj.MultAmb(obj.Config.scattering);
                collision.Scattering = C;
                for i = rows
                    obj.L{i, i} = obj.L{i, i} - C*PS(i, m+n+2);
                end
                if m == 0 && n > 0
                    w = state.VRhsWeights*obj.Config.E;
                    collision.IsotropicWeights = w(:);
                    if ~skipMicro
                        for i = 1:n
                            for j = 1:n
                                obj.L{i, j} = obj.L{i, j} + C*w(j)*PS(i, n+2);
                            end
                        end
                    end
                end
            end
            if ~isempty(obj.Config.absorption)
                C = obj.MultAmb(obj.Config.absorption);
                collision.Absorption = C;
                for i = rows
                    obj.L{i, i} = obj.L{i, i} - C*PS(i, m+n+3);
                end
            end
        end

        function obj = setSourceTerm(obj, state)
            %SETSOURCETERM Bind one owned stage workspace to the source action.
            if isempty(obj.Config.bc)&&isempty(obj.Config.kineticSource)
                obj.S=[];
                return
            end
            stage=state.stageWorkspace();
            if isempty(obj.Config.bc)
                % A physical source on fixed spaces is explicitly independent
                % of the candidate; preserve the linear implicit-stage path.
                obj.S=struct('timeFunction',@(t)obj.computeSource(stage,[],t));
            else
                obj.S=@(W,t)obj.computeSource(stage,W,t);
            end
        end

        function S = computeSource(obj, stage, W, t)
            %COMPUTESOURCE Evaluate a candidate using disposable local values.
            % U/G determine outflow traces; F is a derived display field and is
            % neither reconstructed nor read here. No accepted-state mutation,
            % restore transaction, clock or history write occurs in this call.
            m=stage.NVMacroDofs;n=stage.NVMicroDofs;ng=stage.NXDofs;
            if ~isempty(obj.Config.bc)
                assert(isnumeric(W)&&iscolumn(W)&&numel(W)==ng*(m+n)&&all(isfinite(W),'all'), ...
                    'mdemat:radiation:StageState', ...
                    'A boundary source requires the finite packed U/G stage vector.');
                stage.Dofs.U=reshape(W(1:ng*m),ng,m);
                stage.Dofs.G=reshape(W(ng*m+1:end),ng,n);
            end
            stage.reset();
            S=repmat({sparse(ng,1)},m+n,1);
            if ~isempty(obj.Config.kineticSource)
                S=obj.addSource(stage,t,S);
            end
            if ~isempty(obj.Config.bc)
                S=obj.addBc(stage,t,S);
            end
            S=vertcat(S{:});
        end

        function S = addSource(obj, state, t, S)
            % ADDSOURCE Add source contributions to right-hand side.

            m = state.NVMacroDofs;
            n = state.NVMicroDofs;
            PS = obj.Pattern.scaling;
            % nl = state.XDisc.NLocalDofs;

            state.Coefs.SU = state.macroFit(obj.Config.kineticSource, t=t);
            state.Coefs.SG = state.microFit(obj.Config.kineticSource, t=t);

            SU = state.Coefs.SU .* PS(1:m, m+n+3).';
            SG = state.Coefs.SG .* PS(m+1:m+n, m+n+3).';

            for i = 1:m
                S{i} = SU(:, i);
            end
            for i = 1:n
                S{m+i} = SG(:, i);
            end
        end

        function S = addBc(obj, state, t, S)
            % ADDBC Add boundary condition contributions to right-hand side.

            PFT = obj.Pattern.freeTransport;
            PS = obj.Pattern.scaling;
            m = state.NVMacroDofs;
            n = state.NVMicroDofs;
            ng = state.XDisc.NGlobalDofs;
            nd = state.NXDims;
            
            %< Macro Bcs
            % Projection stages return points-by-fields. FE callbacks use
            % fields-by-points, including the otherwise ambiguous square
            % case; transpose without conjugating physical complex values.
            fU = @(x, LFI) state.macroTraceEvaluate(LFI, obj.Config.bc, x=x, t=t).';
            if m > 0
                bU = obj.AdjAmb.assembleBoundaryPair(eye(nd), fU, mode='face');
            end

            %< Macro-macro transport BCs
            for i = 1:m
                for j = 1:m
                    a = squeeze(PFT(i, j, :));
                    if all(a == 0), continue; end
                    if ~isempty(obj.Config.xPenaltyType{1, 1})
                        if i < j
                            D = sparse(ng, 1);
                            for d = 1:nd
                                if a(d) == 0, continue; end
                                D = D - a(d) * bU{1, 1}{d}(:, i);
                            end
                            S{i} = S{i} - D * PS(i, 1+j);
                        end
                    end

                    if i > j 
                        D = sparse(ng, 1);
                        for d = 1:nd
                            if a(d) == 0, continue; end
                            D = D + a(d) * bU{2, 1}{d}(:, j);
                        end
                        S{i} = S{i} - D * PS(i, 1+j);
                    end
                end
            end

            %< Macro-micro transport BCs
            for i = 1:m
                for j = 1:n
                    a = squeeze(PFT(i, m + j, :));
                    if all(a == 0), continue; end
                    if ~isempty(obj.Config.xPenaltyType{1, 1})
                        D = sparse(ng, 1);
                        if mod(state.Levels(i), 2) == 0
                            aa = squeeze(PFT(m+j, i, :));
                            for d = 1:nd
                                if a(d) == 0 || aa(d) == 0, continue; end
                                D = D - aa(d) * a(d) * bU{1, 1}{d}(:, i);
                            end
                        else
                            for d = 1:nd
                                if a(d) == 0, continue; end
                                D = D - a(d) * bU{1, 1}{d}(:, i);
                            end
                        end
                        S{i} = S{i} - D * PS(i, 1+m+j);
                    end
                end
            end

            %< Micro-macro transport BCs
            for i = 1:n
                for j = 1:m
                    a = squeeze(PFT(m + i, j, :));
                    if all(a == 0), continue; end
                    D = sparse(ng, 1);
                    for d = 1:nd
                        if a(d) == 0, continue; end
                        D = D + a(d) * bU{2, 1}{d}(:, j);
                    end
                    S{m+i} = S{m+i} - D * PS(m+i, 1+j);
                end
            end

            %< Micro-micro transport BCs
            % state.reset();
            if n > 0
                V = state.VRhsNodes;
                fG = @(x, LFI) state.microTraceEvaluate(LFI, obj.Config.bc, x=x, t=t).';
                bG = obj.AdjAmb.assembleBoundaryPair(eye(nd), fG, mode='face_full');
                % Boundary callbacks have all run. During the algebra below,
                % face geometry and each velocity's inflow DOFs are fixed;
                % they do not depend on output mode i. Keep this reuse local
                % to one source evaluation so changed callback data and
                % accepted states are never hidden behind a persistent cache.
                nf = state.XDisc.Element.Geometry.NFaces;
                boundaryFaces = cell(1, nf);
                for LFI = 1:nf
                    boundaryFaces{LFI} = mdemat.custom.dg.boundaryFacePlan(state.XDisc,LFI);
                end
                inflowDofs = cell(n, nf);
                for j = 1:n
                    if ~any(PFT(m+(1:n), m+j, :) ~= 0, 'all'), continue; end
                    for LFI = 1:nf
                        face = boundaryFaces{LFI};
                        inflow = sum(face.Normals .* V(:, j), 1) < 0;
                        K = state.XDisc.dofIndices(face.Elements(inflow));
                        inflowDofs{j, LFI} = K(:);
                    end
                end
            end

            for i = 1:n
                for j = 1:n
                    a = squeeze(PFT(m + i, m + j, :));
                    if all(a == 0), continue; end
                    for LFI = 1:nf
                        K = inflowDofs{j, LFI};
                        if ~isempty(K)
                            D = sparse(length(K), 1);
                            for d = 1:nd
                                if a(d) == 0, continue; end
                                G = bG{2, 1}{LFI}{d}(:, j);
                                D = D + a(d) * G(K);
                            end
                            D = sparse(K, 1, D, ng, 1);
                            S{m+i} = S{m+i} - D * PS(m+i, 1+m+j);
                        end
                    end
                end
            end
        end

        function state = applyFilter(obj, state)
            % APPLYFILTER Apply spectral filter to macro angular coefficients.
            %
            %   state = applyFilter(obj, state) damps the higher angular
            %   modes of the macro DOFs @a state.Dofs.U to suppress Gibbs
            %   oscillations from the truncated angular basis.
            %
            %   Two filter types are available:
            %
            %   'rot' applies rational attenuation per accepted step:
            %   sigma_k=1/(1+(s_N^{-1}-1)*eta_k^4). Fixed filterStrength
            %   changes the filtered model as the time step changes.
            %
            %   'exp' — Vandeven exponential filter. Applies
            %   \f$ \sigma_k = \exp(-\alpha \eta_k^p) \f$ where
            %   \f$ \eta_k = (k - k_c)/(N - k_c) \f$. Preserves accuracy of
            %   order @a filterOrder below the cutoff.
            %
            %   'exp' interprets filterStrength as attenuation per unit time;
            %   'rot' uses attenuation per accepted step. Set filterCollisionRate to
            %   \f$ \sigma_s +
            %   \sigma_a \f$ to compensate for physical collision damping
            %   that already acts on higher modes.

            m = state.NVMacroDofs;
            if m == 0
                return;
            end

            k = state.Levels(1:m);
            kmax = max(k);

            if kmax == 0
                return;
            end

            tp = obj.Config.filterType;
            sN = obj.Config.filterStrength;
            p = obj.Config.filterOrder;
            dt = obj.TDisc.StepSize;
            kc = round(obj.Config.filterCutoff * kmax);

            if kmax <= kc
                return;
            end

            %< Adjust target for physical collision damping already present
            cr = obj.Config.filterCollisionRate;
            sN_eff = sN * exp(cr * dt);
            if sN_eff >= 1
                return;
            end

            %< Normalized level relative to cutoff
            eta = max(k - kc, 0) / (kmax - kc);

            switch lower(tp)
                case 'rot'
                    %< Biharmonic rotational diffusion (Pade form)
                    %< sigma_k = 1/(1 + c * (k-kc)^4)
                    %< where c is chosen so that sigma(kmax) = sN_eff
                    alpha = (1/sN_eff - 1) / (kmax - kc)^4;
                    % alpha = alpha .* dt.^(1 - eta.^p);
                    sigma = 1 ./ (1 + alpha .* max(k - kc, 0).^4);
                case 'exp'
                    %< Vandeven exponential filter (time-consistent)
                    %< sigma_k = exp(-alpha * dt * eta^p)
                    %< filterStrength = target cumulative attenuation per unit time
                    %< at k=kmax: cumulative sigma = sN_eff^T (dt-independent)
                    alpha = -log(sN_eff);
                    sigma = exp(-alpha .* dt .* eta.^p);
                otherwise
                    sigma = ones(1, m);
            end

            sigma(k <= kc) = 1;
            state.Dofs.U = state.Dofs.U .* sigma;
        end

        function state = applyPositivityLimiter(obj, state)
            % APPLYPOSITIVITYLIMITER Apply positivity limiter to density.
            %
            %   state = applyPositivityLimiter(obj, state) enforces
            %   non-negativity of the zeroth velocity moment (density) in
            %   the macro DOFs @a state.Dofs.U(:,1).
            %
            %   Two limiter types are available via config.positivityLimiterType:
            %
            %   - 'cutoff': Clamps negative cell averages to zero. Simple but
            %     NOT mass-conservative; adds spurious mass when cell averages
            %     are negative.
            %
            %   - 'zhang_shu' (default): Zhang-Shu (2010) limiter. Scales
            %     within-element spatial fluctuations to enforce
            %     \f$ u_0(x) \geq 0 \f$ at all quadrature nodes while
            %     preserving the cell average exactly. Mass-conservative
            %     whenever the cell average is non-negative. If the cell
            %     average itself is negative, it is clamped to zero (mass
            %     change is unavoidable in that case).

            state.Dofs.U(:,1) = mdemat.custom.dg.limitPositiveDensity( ...
                state.XDisc,state.Dofs.U(:,1),obj.Config.positivityLimiterType);
        end
    end

end

function report = linearStorageEstimate(state, pattern, scattering, absorption)
% DG volume/face support bounds choose a representation BEFORE GG assembly.
% This is not actual nnz, native allocator peak or an extra numerical cutoff.
m = state.NVMacroDofs;
n = state.NVMicroDofs;
q = m+n;
ng = state.NXDofs;
active = any(pattern.freeTransport ~= 0, 3) & ...
    (pattern.scaling(:, 2:q+1) ~= 0);
% Boundary jump penalties can add a macro diagonal absent from PFT(i,i).
% Include every macro diagonal conservatively without a geometry/bias guess.
for i = 1:m, active(i,i) = true; end
if scattering
    active(1:q+1:end) = active(1:q+1:end) | pattern.scaling(:, q+2).';
    if m == 0 && n > 0
        active = active | ((pattern.scaling(:, q+2) ~= 0) & ...
            (state.VRhsWeights(:).' ~= 0));
    end
end
if absorption
    active(1:q+1:end) = active(1:q+1:end) | pattern.scaling(:, q+3).';
end
local = state.XDisc.NLocalDofs;
ne = state.XDisc.NMeshElements;
perBlock = min(ng^2, ne*local^2*(1+state.XDisc.Element.NFluxes));
nonzeros = nnz(active)*perBlock;
report = struct('Representation', 'uncompiled', ...
    'EstimatedCooBytes', 32*nonzeros+8*(ng*q+1), ...
    'EstimatedComplexCscBytes', 24*nonzeros+8*(ng*q+1), ...
    'ActiveBlockUpperCount', nnz(active), 'NonzeroUpperBound', nonzeros, ...
    'SpatialDofs', ng, 'MacroDofs', m, 'MicroDofs', n, ...
    'EstimateScope', 'DG self/face-neighbor support upper bound for representation selection; not measured nnz or peak memory.');
end

function data = compileUnitFieldData(macroBlocks, transport, scaling, velocity, assembly, collision, m, n, ng)
% Only compiled numeric values survive this call; State/assembly/source do not.
nd = size(transport, 3);
coefficients = zeros(n, n, nd, 'like', transport);
upwind = cell(nd, n);
directions = eye(nd);
for d = 1:nd
    coefficients(:, :, d) = transport(m+(1:n), m+(1:n), d) .* ...
        scaling(m+(1:n), 1+m+(1:n));
    for j = 1:n
        if any(coefficients(:, j, d) ~= 0)
            % The ENTIRE original bias fixes sign(v_j dot normal), including
            % oblique faces and zero-velocity ties. No sign-vector grouping.
            upwind{d, j} = assembly.assembleMatrix(directions(:, d), velocity(:, j));
        end
    end
end
if n == 0
    collision.Scattering = [];
    collision.Absorption = [];
end
for index = 1:numel(macroBlocks)
    if nnz(macroBlocks{index}) == 0, macroBlocks{index} = []; end
end
activeColumns = cell(1,m+n);
for i = 1:m+n, activeColumns{i} = find(cellfun(@nnz,macroBlocks(i,:)) > 0); end
data = struct('MacroDofs', m, 'MicroDofs', n, 'SpatialDofs', ng, ...
    'MacroBlocks', {macroBlocks}, 'MacroActiveColumns', {activeColumns}, 'UnitFields', {upwind}, 'Coefficients', coefficients, ...
    'Scattering', collision.Scattering, 'Absorption', collision.Absorption, ...
    'ScatteringScale', scaling(m+(1:n), m+n+2).', ...
    'AbsorptionScale', scaling(m+(1:n), m+n+3).', ...
    'IsotropicWeights', collision.IsotropicWeights);
end

function action = makeUnitFieldAction(data)
% Isolate the anonymous workspace from the owning Scheme and State.
action = @(values, ~) applyUnitFieldData(data, values);
end

function result = applyUnitFieldData(data, packed)
q = data.MacroDofs+data.MicroDofs;
values = reshape(packed, data.SpatialDofs, q);
result = zeros(size(values), 'like', packed);
for i = 1:q
    for j = data.MacroActiveColumns{i}
        result(:, i) = result(:, i)+data.MacroBlocks{i, j}*values(:, j);
    end
end
m = data.MacroDofs;
n = data.MicroDofs;
if n == 0, result = result(:); return; end
g = values(:, m+(1:n));
micro = zeros(size(g), 'like', packed);
for d = 1:size(data.UnitFields, 1)
    work = zeros(size(g), 'like', packed);
    for j = 1:n
        matrix = data.UnitFields{d, j};
        if ~isempty(matrix), work(:, j) = matrix*g(:, j); end
    end
    micro = micro-work*data.Coefficients(:, :, d).';
end
if ~isempty(data.Scattering)
    scattered = data.Scattering*g;
    micro = micro-scattered.*data.ScatteringScale;
    if ~isempty(data.IsotropicWeights)
        micro = micro+(scattered*data.IsotropicWeights)*data.ScatteringScale;
    end
end
if ~isempty(data.Absorption)
    micro = micro-(data.Absorption*g).*data.AbsorptionScale;
end
result(:, m+(1:n)) = result(:, m+(1:n))+micro;
result = result(:);
end

function report = unitFieldPayload(data)
% Logical payload sum can double-count shared COW storage; it is not a peak.
values = [data.MacroBlocks(:); data.UnitFields(:); {data.Scattering; data.Absorption}];
bytes = 0;
nonzeros = 0;
for index = 1:numel(values)
    matrix = values{index};
    info = whos('matrix');
    bytes = bytes+info.bytes;
    nonzeros = nonzeros+nnz(matrix);
end
report = struct('MatrixPayloadBytes', bytes, 'MatrixNonzeros', nonzeros, ...
    'UnitFieldCount', nnz(~cellfun(@isempty, data.UnitFields)), ...
    'Scope', 'Summed compiled numeric matrix whos payload; COW aliases and nonmatrix metadata make this distinct from total process or peak memory.');
end

function values=evaluatePhysicalReference(reference,X,velocity,time)
arity=nargin(reference);
if arity==2
    values=reference(X,velocity);
elseif arity==3
    values=reference(X,velocity,time);
else
    values=reference(X,velocity,t=time);
end
assert(isnumeric(values)&&isvector(values)&&numel(values)==size(X,2)&&all(isfinite(values)), ...
    'mdemat:radiation:ReferenceValues','A physical reference supplies one finite value per x/v pair.');
values=reshape(values,1,[]);
end
