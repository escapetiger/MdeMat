classdef MacroMicroState < mdemat.custom.execution.KineticState
    % MACROMICROSTATE State class for macro-micro radiation transport.
    %
    %   MacroMicroState represents the solution state for linear kinetic
    %   equations using orthogonal decomposition into macroscopic and
    %   microscopic components based on the paper "An Orthogonal Implicit
    %   Integrator for Multiscale Linear Kinetic Equations".
    %
    %   The macro-micro decomposition splits the distribution function:
    %
    %   \f[
    %       f(x,v,t) = u(x,v,t) + g(x,v,t)
    %   \f]
    %
    %   where \f$u\f$ is the macroscopic component and \f$g\f$ is the
    %   microscopic component.
    %
    % See also:
    %   mdemat.custom.execution.KineticState, mdemat.custom.kinetic.WeightedSumSpace

    properties (Constant)
        IsMacroComputed = 0b01 % Macro computation mask
        IsMicroComputed = 0b10 % Micro computation mask
        IsAllComputed = 0b11 % All computation mask
    end

    properties
        Levels % Basis levels
        Decomposition % Decomposition levels
        Cache % Precomputed values
        Status % Cache status
    end

    properties (Access=private)
        ProjectionRunning = false
    end

    properties (Dependent)
        NXDims % Number of spatial dimensions
        NVDims % Number of velocity dimensions
        NXDofs % Number of spatial degrees of freedom
        NVDofs % Number of velocity degrees of freedom (total modes)
        NVMacroDofs % Number of velocity degrees of freedom (macroscopic modes)
        NVMicroDofs % Number of velocity degrees of freedom (microscopic modes)
        VLhsNodes % Velocity nodes in Cartesian coordinates
        VLhsWeights % Velocity weights in Cartesian coordinates
        VLhsBasisValues % Macroscopic basis function values at velocity nodes
        VLhsMass % Macroscopic basis function mass matrix
        VRhsNodes % Velocity nodes in Cartesian coordinates
        VRhsWeights % Velocity weights in Cartesian coordinates
        VRhsBasisValues % Microscopic basis function values at velocity nodes
        VNodes % All velocity nodes
        VInflowIndices % Velocity inflow indices for each boundary
        VOutflowIndices % Velocity outflow indices for each boundary
    end

    methods
        function obj = MacroMicroState(xDisc, vDisc)
            % MACROMICROSTATE Construct an instance of MacroMicroState.
            %
            %   obj = MacroMicroState(xDisc, vDisc) creates a macro-micro
            %   state with the specified spatial discretization @a xDisc
            %   and velocity WeightedSumSpace discretization @a vDisc.

            arguments
                xDisc (1, 1) mdemat.common.fem.Space
                vDisc (1, 1) mdemat.custom.kinetic.WeightedSumSpace
            end

            obj@mdemat.custom.execution.KineticState(xDisc, vDisc);

            %< Set degrees of freedom following equation: f = u + g
            obj.setDof('U', []); % Macroscopic component
            obj.setDof('G', []); % Microscopic component
            obj.setDof('F', []); % Kinetic component

            %< Set coefficients for radiation transport equation
            obj.setCoefficient('CS', []); % Scattering coefficient
            obj.setCoefficient('CA', []); % Absorption coefficient
            obj.setCoefficient('SU', []); % Macroscopic source
            obj.setCoefficient('SG', []); % Microscopic source

            %< Set history for free energy
            obj.setHistory('time', []);
            obj.setHistory('mass', []);
            obj.setHistory('freeEnergy', []); % |f|^2/2
            obj.setHistory('L2Entropy', []); % |f-\rho M|
            obj.setHistory('L2FDistance', []); % |f-f_\infty|
            obj.setHistory('L2RhoDistance', []); % |\rho-\rho_\infty|

            %< Reset cache and status
            obj.setLevels();
            obj.reset();
            obj.Decomposition = [];
        end

        function set.Levels(obj,value)
            obj.assertProjectionIdle();obj.Levels=value;
        end
        function set.Decomposition(obj,value)
            obj.assertProjectionIdle();obj.Decomposition=value;
        end
        function set.Cache(obj,value)
            obj.assertProjectionIdle();obj.Cache=value;
        end
        function set.Status(obj,value)
            obj.assertProjectionIdle();obj.Status=value;
        end

        function newObj = refine(obj, nLevels)
            % REFINE Create refined macro-micro state.
            %
            %   newObj = refine(obj, nLevels) creates a refined macro-micro
            %   state by refining only the spatial discretization while
            %   keeping the velocity discretization unchanged.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                nLevels{mustBeNonnegative, mustBeInteger}
            end

            newXDisc = obj.XDisc.refine(nLevels);
            newVDisc=obj.VDisc.copy();
            newObj=obj.copy();newObj.XDisc=newXDisc;newObj.VDisc=newVDisc;newObj.clearNumericValues();
            newObj.Levels = obj.Levels;
            newObj.Decomposition = obj.Decomposition;
        end
        
        function workspace = stageWorkspace(obj)
            %STAGEWORKSPACE Independent scratch sharing read-only discretizations.
            % Construction reads mode metadata but never changes sum weights.
            % Only this workspace receives candidate U/G, source coefficients
            % and transient sampling caches. Accepted history/F are not copied.
            arguments
                obj (1,1) mdemat.application.radiation.MacroMicroState
            end
            workspace=obj.copy();workspace.clearNumericData();
            workspace.Levels=obj.Levels;
            workspace.Decomposition=obj.Decomposition;
            workspace.Coefs=obj.Coefs;
        end

        function obj = updateHistory(obj, t)
            % UPDATEHISTORY Update history data.
            %
            %   obj = updateHistory(obj, t) computes history data at
            %   time @a t.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                t (1, 1) {mustBeNumeric, mustBeReal, mustBeFinite}
            end

            m = obj.NVMacroDofs;
            n = obj.NVMicroDofs;
            ne = obj.XDisc.NMeshElements;
            [xRef,wxq] = obj.spatialQuadrature();
            nxq = size(xRef,2);
            detJac = abs(obj.XDisc.Mesh.computeElementJacobianDeterminants());

            %< Mass: rho
            rho = obj.density(xRef);
            rho = wxq * reshape(rho, nxq, []);
            rho = detJac(:).' * reshape(rho, ne, []);
            mass = sum(rho);

            %< Coefficient norm; equals a physical energy only with the
            %  appropriate orthonormal, unscaled velocity representation.
            freeEnergy = 0;

            if m > 0
                CU = obj.XDisc.eval(xRef, obj.Dofs.U);
                CU = wxq * reshape(abs(CU).^2, nxq, []);
                CU = detJac(:).' * reshape(CU, ne, []);
                freeEnergy = freeEnergy + sum(CU) / 2;
            end

            if n > 0
                CG = obj.XDisc.eval(xRef, obj.Dofs.G);
                CG = wxq * reshape(abs(CG).^2, nxq, []);
                CG = detJac(:).' * reshape(CG, ne, []);
                freeEnergy = freeEnergy + sum(CG) / 2;
            end

            % Calculate the whole diagnostic row before committing any slot.
            history = obj.History;
            history.time(end+1) = t;
            history.mass(end+1) = mass;
            history.freeEnergy(end+1) = freeEnergy;
            obj.History = history;
        end

        function obj = setScaling(obj, epsilon)
            % SETSCALING Set the scaling weights based on the scaling parameter.
            %
            %   obj = setScaling(obj, epsilon) sets the scaling weights
            %   based on the scaling parameter @a epsilon.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                epsilon{mustBePositive}
            end

            obj.assertProjectionIdle();

            m = obj.NVMacroDofs;
            n = obj.NVMicroDofs;

            w = epsilon .^ obj.Decomposition(1:m);
            obj.VDisc.setLhsWeight(w);
            w = epsilon .^ obj.Decomposition(m+(1:n));
            obj.VDisc.setRhsWeight(w);
        end

        function obj = setLevels(obj)
            % SETLEVELS Set the basis levels based on the velocity space.

            arguments
                obj mdemat.application.radiation.MacroMicroState
            end

            obj.assertProjectionIdle();

            m = obj.NVMacroDofs;
            n = obj.NVMicroDofs;

            if m == 0
                obj.Levels = ones(1, n);
                return;
            end

            vBasis = obj.VDisc.Lhs.Basis.Lhs;

            assert(isprop(vBasis, 'ModeDegrees'), ...
                'MdeMat:Radiation:UnsupportedModeMetadata', ...
                'The macro basis must declare its mathematical mode degrees.');
            degrees = vBasis.ModeDegrees(:).';
            assert(numel(degrees) == m && all(isfinite(degrees)) && ...
                all(degrees >= 0 & degrees == fix(degrees)), ...
                'MdeMat:Radiation:InvalidModeMetadata', ...
                'One nonnegative integer degree is required per macro mode.');
            obj.Levels = [degrees, repmat(max(degrees)+1, 1, n)];
        end

        function obj = setDecomposition(obj, mode)
            % SETDECOMPOSITION Set the decomposition levels.
            %
            %   obj = setDecomposition(obj, mode) sets the decomposition
            %   levels based on the decomposition @a mode. Valid modes are
            %   '' (disabled), 'partial', and 'full'.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                mode char{mustBeMember(mode, {'', 'partial', 'full'})}
            end

            obj.assertProjectionIdle();

            m = obj.NVMacroDofs;
            n = obj.NVMicroDofs;

            switch mode
                case 'full'
                    obj.Decomposition = obj.Levels;
                case 'partial'
                    obj.Decomposition = [0, ones(1, m+n-1)];
                otherwise
                    obj.Decomposition = zeros(1, m + n);
            end
        end

        function F = distribution(obj, xRef, v)
            % DISTRIBUTION Compute distribution function.
            %
            %   F = distribution(obj, xRef, v) computes the distribution
            %   function at reference points @a xRef with velocity @a v.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                xRef{mustBeNumeric}
                v{mustBeNumeric}
            end

            m = obj.NVMacroDofs;
            n = obj.NVMicroDofs;

            if m > 0 && n == 0
                U = obj.Dofs.U;
                U = obj.XDisc.eval(xRef, U); % Stored macro moments.
                coefficients = obj.macroCoefficients(U.');
                F = obj.VDisc.Lhs.eval(v, coefficients);
            elseif m == 0 && n > 0
                G = obj.Dofs.G;
                G = obj.XDisc.eval(xRef, G); % (nx*nq, n)
                F = obj.VDisc.evalRhs(v, G.');
            else
                U = obj.Dofs.U;
                U = obj.XDisc.eval(xRef, U); % (nx*nq, m)
                G = obj.Dofs.G;
                G = obj.XDisc.eval(xRef, G); % (nx*nq, n)
                coefficients = obj.macroCoefficients(U.');
                F = obj.VDisc.Lhs.eval(v, coefficients) + ...
                    obj.VDisc.evalRhs(v, G.'); % (nx*nq, nv)
            end
        end

        function dofs = historyDofs(obj, packed)
            % HISTORYDOFS Reconstruct derived F from accepted U/G history.
            layout = obj.coefficientLayout(["U", "G"]);
            blocks = historyDofs@mdemat.custom.execution.SpatialState(obj, packed, layout);
            snapshot = obj.copy();
            snapshot.Dofs.U = blocks.U;
            snapshot.Dofs.G = blocks.G;
            snapshot.kineticReconstruct();
            dofs = snapshot.Dofs;
        end

        function rho = density(obj, xRef, options)
            % DENSITY Sum the physical angular integral of each summand.
            %   Each space uses its own rule, preserving resolved macro
            %   moments when the micro rule undersamples those modes.
            %   Include both summand weights and off-manifold micro moments;
            %   contract angular moments before one spatial evaluation.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                xRef {mustBeNumeric}
                options.EI = (1:obj.XDisc.NMeshElements).'
            end

            coefficients = zeros(obj.NXDofs,1);
            if obj.NVMacroDofs > 0
                moments = angularDensityMoments(obj.VDisc.Lhs);
                % U stores macro moments; weights apply before M^{-1}.
                moments = obj.VDisc.Lhs.Mass.'\moments;
                if ~isempty(obj.VDisc.LhsWeight)
                    moments = moments.*obj.VDisc.LhsWeight;
                end
                coefficients = obj.Dofs.U*moments;
            end
            if obj.NVMicroDofs > 0
                moments = angularDensityMoments(obj.VDisc.Rhs);
                if ~isempty(obj.VDisc.RhsWeight)
                    moments = moments.*obj.VDisc.RhsWeight;
                end
                coefficients = coefficients+obj.Dofs.G*moments;
            end
            rho = obj.XDisc.eval(xRef,coefficients,EI=options.EI);
        end

        function obj = kineticReconstruct(obj, options)
            arguments
                obj mdemat.application.radiation.MacroMicroState
                options.v {mustBeNumeric} = []
            end

            if isempty(options.v)
                if ~isempty(obj.VDisc.Rhs)
                    v = obj.VDisc.Rhs.Projection.Nodes;
                else
                    v = obj.VDisc.Lhs.Projection.Nodes;
                end
            else
                v = options.v;
            end

            % Angular reconstruction is linear and commutes with every
            % scalar spatial basis. Act on coefficients directly: sampling
            % and projecting back only adds work and quadrature roundoff.
            F = zeros(obj.XDisc.NGlobalDofs,size(v,2),'like',obj.Dofs.U);
            if obj.NVMacroDofs > 0
                coefficients = obj.macroCoefficients(obj.Dofs.U.');
                F = obj.VDisc.Lhs.eval(v,coefficients);
            end
            if obj.NVMicroDofs > 0
                F = F+obj.VDisc.evalRhs(v,obj.Dofs.G.');
            end
            assert(isequal(size(F),[obj.XDisc.NGlobalDofs,size(v,2)]), ...
                'mdemat:radiation:ReconstructionShape', ...
                'Reconstructed coefficients require spatial rows and angular columns.');
            obj.Dofs.F = F;
        end

        function obj = reset(obj)
            % RESET Resets the cache and status.

            arguments
                obj mdemat.application.radiation.MacroMicroState
            end

            obj.assertProjectionIdle();

            obj.Cache = [];
            obj.Status = 0b00;
        end

        function obj = lazyFit(obj, f, options)
            % LAZYFIT Lazily fits the function handle to the state.
            %
            %   When both macro (m > 0) and micro (n > 0) modes are present,
            %   this function evaluates f at both macro and micro velocity
            %   nodes. Macro coefficients are computed using macro nodes,
            %   while micro coefficients need f evaluated at micro nodes.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                f function_handle
                options.x double = []
                options.v double = []
                options.t double = 0
            end

            obj.assertProjectionIdle();

            ng = obj.XDisc.NGlobalDofs;
            m = obj.NVMacroDofs;
            n = obj.NVMicroDofs;

            if nargin(f) == 1
                obj.Cache.C = obj.XDisc.fit(f);
                obj.Cache.C = reshape(obj.Cache.C, ng, []);
                return;
            end

            t = options.t;
            nArgs = nargin(f);

            %< For macro coefficients, use macro velocity nodes
            if m > 0
                VVMacro = obj.VLhsNodes;
                B = obj.VLhsBasisValues;
                w = obj.VLhsWeights;
                nvMacro = size(VVMacro, 2);

                obj.Cache.F = zeros(ng, nvMacro);
                for k = 1:nvMacro
                    vk = VVMacro(:, k);
                    if nArgs == 2
                        fk = @(x) f(x, repmat(vk, 1, size(x, 2)));
                    else
                        fk = @(x) f(x, repmat(vk, 1, size(x, 2)), t);
                    end
                    obj.Cache.F(:, k) = obj.XDisc.fit(fk);
                end

                S = mdemat.common.integrate.sampleToMoments(obj.Cache.F.', B, w);
                obj.Cache.C = obj.VDisc.Lhs.solveMoments(S);
            end

            %< For micro coefficients, evaluate f at micro velocity nodes
            if n > 0
                VVMicro = obj.VRhsNodes;
                nvMicro = size(VVMicro, 2);

                obj.Cache.F = zeros(ng, nvMicro);
                for k = 1:nvMicro
                    vk = VVMicro(:, k);
                    if nArgs == 2
                        fk = @(x) f(x, repmat(vk, 1, size(x, 2)));
                    else
                        fk = @(x) f(x, repmat(vk, 1, size(x, 2)), t);
                    end
                    obj.Cache.F(:, k) = obj.XDisc.fit(fk);
                end
            end
        end

        function obj = lazyFEval(obj, f, options)
            % LAZYFEVAL Lazily evaluates the function handle to the state.
            %
            %   When both macro (m > 0) and micro (n > 0) modes are present,
            %   this function evaluates f at both macro and micro velocity
            %   nodes. Macro coefficients are computed using macro nodes,
            %   while micro coefficients need f evaluated at micro nodes.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                f function_handle
                options.x double = []
                options.v double = []
                options.t double = 0
            end

            obj.assertProjectionIdle();

            m = obj.NVMacroDofs;
            n = obj.NVMicroDofs;

            if isempty(options.x)
                I = (1:obj.XDisc.NMeshElements).';
                xRef = obj.spatialQuadrature();
                XX = obj.XDisc.Mesh.collocate(xRef, I);
            else
                XX = options.x;
            end

            if nargin(f) == 1
                obj.Cache.C = f(XX);
                obj.Cache.C = reshape(obj.Cache.C, size(XX, 2), []);
                return;
            end

            t = options.t;

            %< When specific velocity is provided, just evaluate directly
            if ~isempty(options.v)
                VV = options.v;
                X = kron(ones(1, size(VV, 2)), XX);
                V = kron(VV, ones(1, size(XX, 2)));

                if nargin(f) == 2
                    obj.Cache.F = f(X, V);
                else
                    obj.Cache.F = f(X, V, t);
                end
                obj.Cache.F = reshape(obj.Cache.F, size(XX, 2), []);
                obj.Cache.C = [];
                obj.Cache.UsedFit = false;
                return;
            end

            %< For macro coefficients, use macro velocity nodes
            if m > 0
                VV = obj.VLhsNodes;
                B = obj.VLhsBasisValues;
                w = obj.VLhsWeights;

                X = kron(ones(1, size(VV, 2)), XX);
                V = kron(VV, ones(1, size(XX, 2)));

                if nargin(f) == 2
                    obj.Cache.F = f(X, V);
                else
                    obj.Cache.F = f(X, V, t);
                end
                obj.Cache.F = reshape(obj.Cache.F, size(XX, 2), []);

                S = mdemat.common.integrate.sampleToMoments(obj.Cache.F.', B, w);
                obj.Cache.C = obj.VDisc.Lhs.solveMoments(S);
            end

            %< For micro coefficients, evaluate f at micro velocity nodes
            if n > 0
                VV = obj.VRhsNodes;

                X = kron(ones(1, size(VV, 2)), XX);
                V = kron(VV, ones(1, size(XX, 2)));

                if nargin(f) == 2
                    obj.Cache.F = f(X, V);
                else
                    obj.Cache.F = f(X, V, t);
                end
                obj.Cache.F = reshape(obj.Cache.F, size(XX, 2), []);
            end

            %< Mark that lazyFEval was used
            obj.Cache.UsedFit = false;
        end

        function obj = lazyTraceEvaluate(obj, LFI, f, options)
            % LAZYTRACEEVALUATE Lazily evaluates the function handle on
            % boundary trace points.
            %
            %   obj = lazyTraceEvaluate(obj, LFI, f) evaluates function @a
            %   f on the boundary faces @LFI. For outflow velocities, uses
            %   the internal solution instead of the BC function.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                LFI {mustBePositive, mustBeInteger}
                f function_handle
                options.x double = []
                options.v double = []
                options.t double = 0
            end

            obj.assertProjectionIdle();

            m = obj.NVMacroDofs;
            n = obj.NVMicroDofs;
            t = options.t;

            %< Get boundary nodes
            face = mdemat.custom.dg.boundaryFacePlan(obj.XDisc,LFI);
            EI = face.Elements;
            if isempty(obj.XDisc.Element.Recipe)
                % Reading owned trace nodes must not invoke an overridable
                % mathematical flux stage on a derived explicit element.
                xRef = obj.XDisc.Element.Flux(LFI).Nodes;
                if isempty(options.x)
                    XX = obj.XDisc.Mesh.collocate(xRef,EI);
                else
                    XX = options.x;
                end
            else
                if isempty(options.x)
                    batch = mdemat.common.fem.facetQuadrature(obj.XDisc,face.FacetIds.');
                    XX = reshape(batch.Boundary.Coordinates,obj.NXDims,[]);
                else
                    XX = options.x;
                end
                % Native DG assembly supplies one physical face at a time.
                % Locate those actual points, rather than assuming the full
                % Grid batch or identical reference-face point ordering.
                location = mdemat.common.geometry.locatePoints(obj.XDisc.Mesh,XX);
                keep = ismember(location.Cells,face.Elements);
                points = location.PointIndices(keep);
                cells = location.Cells(keep);
                [points,order] = sort(points);cells=cells(order);
                assert(isequal(points,1:size(XX,2)), ...
                    'mdemat:radiation:TraceLocation', ...
                    'Every boundary sample must belong to one selected face owner.');
                reference = location.ReferenceCoordinates(:,keep);
                xRef = reference(:,order);
                [~,positions] = ismember(cells,face.Elements);
                face.Elements = cells(:);
                face.Normals = face.Normals(:,positions);
                face.Pointwise = true;
                EI = face.Elements;
            end
            nxx = size(XX, 2);

            if m > 0 && n > 0 && isempty(options.v)
                obj.lazyTraceEvaluateMixed( ...
                    face, f, xRef, XX, nxx, t);
                return;
            end

            %< Get velocity nodes
            if ~isempty(options.v)
                VV = options.v;
            elseif m > 0
                VV = obj.VLhsNodes;
            else
                VV = obj.VRhsNodes;
            end

            X = kron(ones(1, size(VV, 2)), XX);
            V = kron(VV, ones(1, nxx));

            if nargin(f) == 2
                obj.Cache.F = f(X, V);
            else
                % Three-argument and variadic kinetic boundary callbacks.
                obj.Cache.F = f(X, V, t);
            end
            obj.Cache.F = reshape(obj.Cache.F, nxx, []);

            % Facet normals vary between cells of the same reference-face
            % label on an unstructured mesh. Scatter the element normals to
            % point rows before choosing incoming/outgoing velocity samples.
            outgoing = obj.traceOutflowMask(face, nxx, VV);
            if any(outgoing,'all')
                if m > 0 && n == 0
                    Co = obj.traceSpatialValues(obj.Dofs.U,face,xRef);
                    Uo = obj.macroCoefficients(Co.');
                    internal = obj.VDisc.Lhs.eval(obj.VDisc.Lhs.Projection.Nodes,Uo);
                    assert(isequal(size(internal),size(obj.Cache.F)), ...
                        'mdemat:radiation:TraceShape','Trace values require point rows and velocity columns.');
                    obj.Cache.F(outgoing) = internal(outgoing);
                elseif m == 0 && n > 0
                    coefficients = obj.traceSpatialValues(obj.Dofs.G,face,xRef);
                    internal = obj.VDisc.evalRhs(obj.VDisc.Rhs.Projection.Nodes,coefficients.');
                    assert(isequal(size(internal),size(obj.Cache.F)), ...
                        'mdemat:radiation:TraceShape','Trace values require point rows and velocity columns.');
                    obj.Cache.F(outgoing) = internal(outgoing);
                end
            end

            %< Project to macro coefficients
            if m > 0
                B = obj.VLhsBasisValues;
                w = obj.VLhsWeights;
                S = mdemat.common.integrate.sampleToMoments(obj.Cache.F.', B, w);
                obj.Cache.C = obj.VDisc.Lhs.solveMoments(S);
            end
        end

        function U = macroFit(obj, f, options)
            % MACROFIT Fits the macroscopic component to the function
            % handle.
            %
            %   U = macroFit(obj, f) fits the macroscopic component to
            %   the function handle @a f.
            %
            %   U = macroFit(obj, f, x=X, v=V, t=t) uses specified
            %   evaluation points and time.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                f function_handle
                options.x double = []
                options.v double = []
                options.t double = 0
            end

            [workspace,projectionGuard]=obj.projectionWorkspace(); %#ok<NASGU>

            m = obj.NVMacroDofs;

            if m == 0
                U = [];
                return;
            end

            % Detached actual-class scratch owns only this projection candidate.
            workspace.lazyFit(f, x=options.x, v=options.v, t=options.t);

            U = workspace.macroImpl();

        end

        function G = microFit(obj, f, options)
            % MICROFIT Fits the microscopic component to the function
            % handle.
            %
            %   G = microFit(obj, f) fits the microscopic component to
            %   the function handle @a f.
            %
            %   G = microFit(obj, f, x=X, v=V, t=t) uses specified
            %   evaluation points and time.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                f function_handle
                options.x double = []
                options.v double = []
                options.t double = 0
            end

            [workspace,projectionGuard]=obj.projectionWorkspace(); %#ok<NASGU>

            n = obj.NVMicroDofs;

            if n == 0
                G = [];
                return;
            end

            % Detached actual-class scratch owns only this projection candidate.
            workspace.lazyFit(f, x=options.x, v=options.v, t=options.t);

            G = workspace.microImpl();

        end

        function U = macroFEval(obj, f, options)
            % MACROFEVAL Evaluates the macroscopic component from the
            % function handle.
            %
            %   U = macroFEval(obj, f) evaluates the macroscopic component
            %   from the function handle @a f.
            %
            %   U = macroFEval(obj, f, x=X, v=V, t=t) uses specified
            %   evaluation points and time.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                f function_handle
                options.x double = []
                options.v double = []
                options.t double = 0
            end

            [workspace,projectionGuard]=obj.projectionWorkspace(); %#ok<NASGU>

            m = obj.NVMacroDofs;

            if m == 0
                U = [];
                return;
            end

            % Detached actual-class scratch owns only this projection candidate.
            workspace.lazyFEval(f, x=options.x, v=options.v, t=options.t);

            U = workspace.macroImpl();

        end

        function G = microFEval(obj, f, options)
            % MICROFEVAL Evaluates the microscopic component from the
            % function handle.
            %
            %   G = microFEval(obj, f) evaluates the microscopic component
            %   from the function handle @a f.
            %
            %   G = microFEval(obj, f, x=X, v=V, t=t) uses specified
            %   evaluation points and time.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                f function_handle
                options.x double = []
                options.v double = []
                options.t double = 0
            end

            [workspace,projectionGuard]=obj.projectionWorkspace(); %#ok<NASGU>

            n = obj.NVMicroDofs;

            if n == 0 && isempty(options.v)
                G = [];
                return;
            end

            % Detached actual-class scratch owns only this projection candidate.
            workspace.lazyFEval(f, x=options.x, v=options.v, t=options.t);

            %< When specific velocity is provided, return raw function values
            if ~isempty(options.v)
                G = workspace.Cache.F;
                return;
            end

            G = workspace.microImpl();

        end

        function U = macroTraceEvaluate(obj, i, f, options)
            % MACROTRACEEVALUATE Evaluates the macroscopic component from
            % the function handle on boundary trace points.
            %
            %   U = macroTraceEvaluate(obj, i, f) evaluates the macroscopic
            %   component from function @a f on boundary face @a i.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                i{mustBePositive, mustBeInteger}
                f function_handle
                options.x double = []
                options.v double = []
                options.t double = 0
                options.w double = []
            end

            [workspace,projectionGuard]=obj.projectionWorkspace(); %#ok<NASGU>

            m = obj.NVMacroDofs;

            if m == 0
                U = [];
                return;
            end

            % Detached actual-class scratch owns only this projection candidate.
            workspace.lazyTraceEvaluate(i, f, x=options.x, v=options.v, t=options.t);

            U = workspace.macroImpl();

        end

        function F = kineticFEval(obj, f, options)
            % KINETICFEVAL Evaluate the distribution function from the
            % function handle.
            %
            %   F = kineticFEval(obj, f) evaluates the distribution function
            %   from the function handle @a f at the scheme's Rhs velocity
            %   nodes.
            %
            %   F = kineticFEval(obj, f, x=X, v=V, t=t) uses specified
            %   evaluation points, velocity nodes, and time.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                f function_handle
                options.x double = []
                options.v double = []
                options.t double = 0
            end

            [workspace,projectionGuard]=obj.projectionWorkspace(); %#ok<NASGU>

            if isempty(options.v)
                options.v = obj.VRhsNodes;
            end

            workspace.lazyFEval(f, x=options.x, v=options.v, t=options.t);
            F = workspace.Cache.F;
        end

        function G = microTraceEvaluate(obj, i, f, options)
            % MICROTRACEEVALUATE Evaluates the microscopic component from
            % the function handle on boundary trace points.
            %
            %   G = microTraceEvaluate(obj, i, f) evaluates the microscopic
            %   component from function @a f on boundary face @a i.

            arguments
                obj mdemat.application.radiation.MacroMicroState
                i{mustBePositive, mustBeInteger}
                f function_handle
                options.x double = []
                options.v double = []
                options.t double = 0
                options.w double = []
            end

            [workspace,projectionGuard]=obj.projectionWorkspace(); %#ok<NASGU>

            n = obj.NVMicroDofs;

            if n == 0
                G = [];
                return;
            end

            % Detached actual-class scratch owns only this projection candidate.
            workspace.lazyTraceEvaluate(i, f, x=options.x, v=options.v, t=options.t);

            % invRhs returns weighted physical samples, not micro DOFs.
            % Project/interpolate the residual and remove the configured
            % right-summand scaling exactly as for volume evaluation.
            G = workspace.microImpl();
        end
    
        function obj = lazyTraceEvaluateMixed(obj, face, f, xRef, XX, nxx, t)
            % LAZYTRACEEVALUATEMIXED Trace evaluation for macro-micro case
            % with separate velocity quadrature nodes.

            obj.assertProjectionIdle();
            nArgs = nargin(f);

            VV_M = obj.VLhsNodes;
            VV_u = obj.VRhsNodes;

            %< Evaluate f at macro velocity nodes
            X_M = kron(ones(1, size(VV_M, 2)), XX);
            V_M = kron(VV_M, ones(1, nxx));
            if nArgs == 2
                F_M = f(X_M, V_M);
            else
                F_M = f(X_M, V_M, t);
            end
            F_M = reshape(F_M, nxx, []);

            %< Evaluate f at micro velocity nodes
            X_u = kron(ones(1, size(VV_u, 2)), XX);
            V_u = kron(VV_u, ones(1, nxx));
            if nArgs == 2
                F_u = f(X_u, V_u);
            else
                F_u = f(X_u, V_u, t);
            end
            F_u = reshape(F_u, nxx, []);

            % Outflow is a point-by-velocity mask, not one velocity list
            % shared by all cells carrying this reference-face label.
            Co = obj.traceSpatialValues(obj.Dofs.U,face,xRef);
            Uo = obj.macroCoefficients(Co.');
            Go = obj.traceSpatialValues(obj.Dofs.G,face,xRef).';

            outgoing = obj.traceOutflowMask(face,nxx,VV_M);
            if any(outgoing,'all')
                chart = obj.VDisc.Lhs.Projection.Nodes;
                internal = obj.VDisc.Lhs.eval(chart,Uo)+obj.VDisc.evalRhs(chart,Go);
                assert(isequal(size(internal),size(F_M)), ...
                    'mdemat:radiation:TraceShape','Macro trace values require point rows and velocity columns.');
                F_M(outgoing) = internal(outgoing);
            end
            outgoing = obj.traceOutflowMask(face,nxx,VV_u);
            if any(outgoing,'all')
                chart = obj.VDisc.Rhs.Projection.Nodes;
                internal = obj.VDisc.Lhs.eval(chart,Uo)+obj.VDisc.evalRhs(chart,Go);
                assert(isequal(size(internal),size(F_u)), ...
                    'mdemat:radiation:TraceShape','Micro trace values require point rows and velocity columns.');
                F_u(outgoing) = internal(outgoing);
            end

            %< Store micro values in Cache.F
            obj.Cache.F = F_u;

            %< Project macro from F_M
            B = obj.VLhsBasisValues;
            w = obj.VLhsWeights;
            S = mdemat.common.integrate.sampleToMoments(F_M.', B, w);
            obj.Cache.C = obj.VDisc.Lhs.solveMoments(S);
        end

        function [nodes,weights] = spatialQuadrature(obj)
            % Native recipes and explicit expansions share reference measure.
            element = obj.XDisc.Element;
            if isempty(element.Recipe)
                rule = element.volumeData();nodes=rule.Nodes;weights=rule.Weights;
            else
                [nodes,weights] = mdemat.common.fem.referenceRule( ...
                    element.CellType,2*element.EmbeddedSuperdegree+2);
            end
        end

        function values = traceSpatialValues(obj,coefficients,face,nodes)
            if ~isfield(face,'Pointwise')
                values = obj.XDisc.eval(nodes,coefficients,EI=face.Elements,coefficientLayout='global');
                return
            end
            values = zeros(numel(face.Elements),size(coefficients,2),'like',coefficients);
            for cellId = unique(face.Elements).'
                rows = find(face.Elements==cellId);
                values(rows,:) = obj.XDisc.eval(nodes(:,rows),coefficients, ...
                    EI=cellId,coefficientLayout='global');
            end
        end

        function mask = traceOutflowMask(~,face,nPoints,velocities)
            % Physical point rows are grouped by element, exactly as collocate.
            count=numel(face.Elements);
            if count==0
                assert(nPoints==0,'mdemat:radiation:TraceShape','An empty face selection has no physical points.');
                mask=false(0,size(velocities,2));return
            end
            assert(mod(nPoints,count)==0,'mdemat:radiation:TraceShape', ...
                'Trace points must have the same reference sample count per selected cell.');
            mask=repelem((face.Normals.'*velocities)>0,nPoints/count,1);
        end

        function U = macroImpl(obj)
            % MACROIMPL Implements the macroscopic component from the
            % cached coefficients.

            arguments
                obj mdemat.application.radiation.MacroMicroState
            end

            obj.assertProjectionIdle();

            M = obj.VDisc.Lhs.Mass;
            U = (M * obj.Cache.C).';
            if ~isempty(obj.VDisc.LhsWeight)
                assert(all(obj.VDisc.LhsWeight~=0),'mdemat:radiation:SingularMacroScaling', ...
                    'Recovering macro coefficients requires nonzero summand weights.');
                U = U ./ obj.VDisc.LhsWeight(:).';
            end
        end

        function G = microImpl(obj)
            % MICROIMPL Implements the microscopic component from the
            % cached coefficients.
            %
            %   The micro component is computed as the residual after
            %   removing the macro contribution:
            %
            %   \f[
            %       g(x,v_j) = f(x,v_j) - \sum_k c_k(x) \phi_k(v_j)
            %   \f]
            %
            %   where \f$\phi_k(v)\f$ are macro basis functions evaluated at
            %   the micro velocity nodes \f$v_j\f$.

            arguments
                obj mdemat.application.radiation.MacroMicroState
            end

            obj.assertProjectionIdle();

            m = obj.NVMacroDofs;
            n = obj.NVMicroDofs;

            if n == 0
                G = [];
                return;
            end

            V = obj.VDisc.Rhs.Projection.Nodes;
            F = obj.Cache.F;
            if m > 0
                C = obj.Cache.C;
                F = F - obj.VDisc.Lhs.eval(V, C);
            end
            sampleSpace = obj.VDisc.Rhs;
            if strcmp(sampleSpace.RepresentationType, 'modal')
                quadrature = obj.VDisc.Rhs.Projection;
                embedded=mdemat.common.integrate.sampleToMoments(F.',quadrature.Values,quadrature.Weights);
                G=sampleSpace.solveMoments(embedded).';
            else
                G=sampleSpace.fitSamples(F.').';
            end
            if ~isempty(obj.VDisc.RhsWeight)
                assert(all(obj.VDisc.RhsWeight~=0),'mdemat:radiation:SingularMicroScaling', ...
                    'Recovering micro coefficients requires nonzero summand weights.');
                G = G ./ obj.VDisc.RhsWeight(:).';
            end
        end

    end

    methods
        function n = get.NXDims(obj)
            % GET.NXDIMS Returns the number of spatial dimensions.

            n = obj.XDisc.NDims;
        end

        function n = get.NVDims(obj)
            % GET.NVDIMS Returns the number of velocity dimensions.

            n = obj.VDisc.NDims;
        end

        function n = get.NXDofs(obj)
            % GET.NXDOFS Returns the number of spatial degrees of freedom.

            n = obj.XDisc.NGlobalDofs;
        end

        function n = get.NVDofs(obj)
            % GET.NVDOFS Returns the total number of velocity degrees of
            % freedom.

            n = obj.VDisc.NDofs;
        end

        function n = get.NVMacroDofs(obj)
            % GET.NVMACRODOFS Returns the number of macroscopic velocity
            % modes.

            n = obj.VDisc.NLhsDofs;
        end

        function n = get.NVMicroDofs(obj)
            % GET.NVMICRODOFS Returns the number of microscopic velocity
            % modes.

            n = obj.VDisc.NRhsDofs;
        end

        function V = get.VLhsNodes(obj)
            % GET.VLHSNODES Returns the velocity nodes in Cartesian
            % coordinates.

            if isempty(obj.VDisc.Lhs)
                V = [];
                return;
            end

            nxd = obj.NXDims;
            projection=obj.VDisc.Lhs.Projection;
            V = projection.Nodes;
            G = obj.VDisc.Lhs.Domain;
            if isa(G, 'mdemat.data.geometry.Sphere')
                coordinates = projection.Rule.Coord;
                if strcmpi(coordinates, 'cossph')
                    zenith = 1:G.NDims-2;
                    V(zenith, :) = acos(-V(zenith, :));
                end
                if ~strcmpi(coordinates, 'car')
                    V = G.sphericalToCartesian(V);
                end
            end
            V = V(1:nxd, :);
        end

        function w = get.VLhsWeights(obj)
            % GET.VLHSWEIGHTS Returns the velocity weights.

            if isempty(obj.VDisc.Lhs)
                w = [];
                return;
            end

            w = obj.VDisc.Lhs.Projection.Weights;
        end

        function B = get.VLhsBasisValues(obj)
            % GET.VLHSBASISVALUES Returns the macroscopic basis function
            % values.

            if isempty(obj.VDisc.Lhs)
                B = [];
                return;
            end

            B = obj.VDisc.Lhs.Projection.Values;
        end

        function M = get.VLhsMass(obj)
            % GET.VLHSMASS Returns the macroscopic basis function mass
            % matrix.

            if isempty(obj.VDisc.Lhs)
                M = [];
                return;
            end

            M = obj.VDisc.Lhs.Mass;
        end

        function V = get.VRhsNodes(obj)
            % GET.VRHSNODES Returns the velocity nodes in Cartesian
            % coordinates.

            if isempty(obj.VDisc.Rhs)
                V = [];
                return;
            end

            nxd = obj.NXDims;
            projection=obj.VDisc.Rhs.Projection;
            V = projection.Nodes;
            G = obj.VDisc.Rhs.Domain;
            if isa(G, 'mdemat.data.geometry.Sphere')
                coordinates = projection.Rule.Coord;
                if strcmpi(coordinates, 'cossph')
                    zenith = 1:G.NDims-2;
                    V(zenith, :) = acos(-V(zenith, :));
                end
                if ~strcmpi(coordinates, 'car')
                    V = G.sphericalToCartesian(V);
                end
            end
            V = V(1:nxd, :);
        end

        function w = get.VRhsWeights(obj)
            % GET.VRHSWEIGHTS Returns the velocity weights.

            if isempty(obj.VDisc.Rhs)
                w = [];
                return;
            end

            w = obj.VDisc.Rhs.Projection.Weights;
        end

        function B = get.VRhsBasisValues(obj)
            % GET.VRHSBASISVALUES Returns the microscopic basis function
            % values.

            if isempty(obj.VDisc.Rhs)
                B = [];
                return;
            end

            B = obj.VDisc.Rhs.Projection.Values;
        end

        function V = get.VNodes(obj)
            % GET.VNODES Returns all velocity nodes (from Lhs if
            % available).

            if ~isempty(obj.VDisc.Lhs)
                V = obj.VLhsNodes;
            else
                V = obj.VRhsNodes;
            end
        end

        function I = get.VInflowIndices(obj)
            % GET.VINFLOWINDICES Returns the velocity inflow indices for
            % each boundary face.

            nxd = obj.NXDims;
            V = obj.VNodes;
            I = cell(1, 2*nxd);
            for d = 1:nxd
                I{2*d-1} = find(V(d, :) > 0);
                I{2*d} = find(V(d, :) < 0);
            end
        end

        function I = get.VOutflowIndices(obj)
            % GET.VOUTFLOWINDICES Returns the velocity outflow indices for
            % each boundary face.

            nxd = obj.NXDims;
            V = obj.VNodes;
            I = cell(1, 2*nxd);
            for d = 1:nxd
                I{2*d-1} = find(V(d, :) < 0);
                I{2*d} = find(V(d, :) > 0);
            end
        end
    end

    methods
        function record = snapshot(obj, options)
            %SNAPSHOT Preserve physical state parameters; never persist derived caches.
            arguments
                obj mdemat.application.radiation.MacroMicroState
                options.omitCallbacks (1, 1) logical = false
            end
            record = snapshot@mdemat.custom.execution.KineticState(obj, ...
                omitCallbacks=options.omitCallbacks);
            record.kind = 'macro-micro';
            record.parameters.levels = obj.Levels;
            record.parameters.decomposition = obj.Decomposition;
        end
    end

    methods (Access=private)
        function [workspace,guard]=projectionWorkspace(obj)
            obj.assertProjectionIdle();obj.ProjectionRunning=true;
            guard=onCleanup(@()obj.endProjection());
            % copy preserves the actual method's private parameters and trace
            % coefficients. copyElement detaches summand weights and clears
            % only transient sampling caches; accepted data are never changed.
            workspace=obj.copy();
        end
        function assertProjectionIdle(obj)
            if obj.ProjectionRunning
                error('mdemat:radiation:ProjectionBusy','An active projection cannot be reentered or reconfigured from its callbacks.');
            end
        end
        function endProjection(obj),obj.ProjectionRunning=false;end
    end

    methods (Access = protected)
        function result=copyElement(obj)
            result=copyElement@mdemat.custom.execution.State(obj);
            result.VDisc=obj.VDisc.copy();
            result.ProjectionRunning=false;result.Cache=struct();result.Status=0;
        end
        function value=captureAdditionalWorkspace(obj)
            value=struct('Levels',obj.Levels,'Decomposition',obj.Decomposition, ...
                'Cache',obj.Cache,'Status',obj.Status, ...
                'LhsWeight',obj.VDisc.LhsWeight,'RhsWeight',obj.VDisc.RhsWeight);
        end
        function restoreAdditionalWorkspace(obj,value)
            obj.assertProjectionIdle();
            expected={'Levels';'Decomposition';'Cache';'Status';'LhsWeight';'RhsWeight'};
            if ~isstruct(value)||~isscalar(value)||~isequal(sort(fieldnames(value)),sort(expected))
                error('mdemat:state:RuntimeWorkspace','Macro-micro accepted workspace fields differ.');
            end
            obj.VDisc.setLhsWeight(value.LhsWeight);obj.VDisc.setRhsWeight(value.RhsWeight);
            obj.Levels=value.Levels;obj.Decomposition=value.Decomposition;
            obj.Cache=value.Cache;obj.Status=value.Status;
        end
        function validateRecordData(obj)
            if ~isscalar(obj.XDisc) || ~isa(obj.XDisc, 'mdemat.common.fem.Space') || ...
                    ~isscalar(obj.VDisc) || ~isa(obj.VDisc, 'mdemat.custom.kinetic.WeightedSumSpace')
                error('mdemat:persistence:InvalidState', ...
                    'Physical state representation types do not match this owner.');
            end
            validateRecordData@mdemat.custom.execution.SpatialState(obj);
            if ~all(isfield(obj.Dofs, {'U', 'G', 'F'})) || ...
                    ~all(isfield(obj.Coefs, {'CS', 'CA', 'SU', 'SG'})) || ...
                    ~all(isfield(obj.History, {'time', 'mass', 'freeEnergy'}))
                error('mdemat:persistence:InvalidState', 'Required physical state slots are missing.');
            end
            levels = obj.Levels;
            decomposition = obj.Decomposition;
            if ~isnumeric(levels) || ~isreal(levels) || ...
                    (~isvector(levels) && ~isempty(levels)) || numel(levels) ~= obj.NVDofs || ...
                    any(~isfinite(levels) | levels < 0 | levels ~= fix(levels), 'all') || ...
                    ~isnumeric(decomposition) || ~isreal(decomposition) || ...
                    (~isvector(decomposition) && ~isempty(decomposition)) || ...
                    (~isempty(decomposition) && numel(decomposition) ~= obj.NVDofs) || ...
                    any(~isfinite(decomposition), 'all')
                error('mdemat:persistence:InvalidState', 'Invalid macro-micro levels/decomposition.');
            end
            if ~isempty(obj.Dofs.U) && ...
                    (~ismatrix(obj.Dofs.U) || size(obj.Dofs.U, 2) ~= obj.NVMacroDofs)
                error('mdemat:persistence:InvalidState', 'Invalid U coefficient axes.');
            end
            if ~isempty(obj.Dofs.G) && ...
                    (~ismatrix(obj.Dofs.G) || size(obj.Dofs.G, 2) ~= obj.NVMicroDofs)
                error('mdemat:persistence:InvalidState', 'Invalid G coefficient axes.');
            end
        end
    end

    methods (Access = private)
        function coefficients = macroCoefficients(obj, moments)
            %MACROCOEFFICIENTS Recover C from stored U=M*C divided by weight.
            % Apply the summand weight before the Gram inverse; these two
            % operators need not commute. Ordinary transpose belongs at the
            % calling boundary because the expansion is C.'*basis values.
            if ~isempty(obj.VDisc.LhsWeight)
                moments = obj.VDisc.LhsWeight.*moments;
            end
            coefficients = obj.VDisc.Lhs.solveMoments(moments);
        end
    end

    methods (Static)
        function obj = load(filename, options)
            %LOAD Load a versioned data-only state; callbacks are caller inputs.
            arguments
                filename {mustBeTextScalar}
                options.callbacks (1, 1) struct = struct()
            end
            record = mdemat.utils.io.readRecord(filename);
            obj = mdemat.application.radiation.MacroMicroState.fromRecord(record, callbacks=options.callbacks);
        end

        function obj = fromRecord(record, options)
            arguments
                record (1, 1) struct
                options.callbacks (1, 1) struct = struct()
            end
            record = mdemat.custom.execution.State.validateRecord(record, 'macro-micro');
            record = mdemat.custom.execution.State.bindCallbacks(record, options.callbacks);
            if ~isequal(sort(fieldnames(record.parameters)), {'decomposition'; 'levels'})
                error('mdemat:persistence:InvalidState', 'Macro-micro parameters are incomplete.');
            end
            [xDisc, vDisc] = mdemat.custom.execution.SpatialState.restoreSpaces(record, true);
            obj = mdemat.application.radiation.MacroMicroState(xDisc, vDisc);
            obj.Levels = record.parameters.levels;
            obj.Decomposition = record.parameters.decomposition;
            obj.reset();
            obj.restoreRecordData(record);
            obj.validateRecordData();
        end
    end
end

function moments = angularDensityMoments(space)
% Angular modal factories store a 1/E Gram metric; density uses physical dv.
element = space;
weights = element.Projection.Weights(:);
if strcmp(element.RepresentationType,'modal')
    envelope = element.Basis.Rhs.eval(element.Projection.Nodes);
    weights = weights.*envelope(:).^2;
end
moments = element.Projection.Values*weights;
end
