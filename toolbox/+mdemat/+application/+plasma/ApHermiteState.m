classdef ApHermiteState < mdemat.custom.execution.KineticState
    % APHERMITESTATE

    properties (Dependent)
        VBBox % Derived velocity domain; never stored independently
        NXDofs % Number of spatial degrees of freedom
        NVDofs % Number of velocity degrees of freedom
    end

    methods
        function obj = ApHermiteState(xDisc, vDisc)
            % APHERMITESTATE Construct an instance of ApHermiteState.
            %
            %   obj = ApHermiteState(xDisc, vDisc) creates an AP Hermite
            %   state with the specified spatial discretization @a xDisc
            %   and velocity discretization @a vDisc.

            arguments
                xDisc (1, 1) mdemat.common.fem.Space
                vDisc (1, 1) mdemat.common.spm.SpectralSpace
            end

            obj@mdemat.custom.execution.KineticState(xDisc, vDisc);
            obj.setDof('D', []); % Hermite coefficients
            obj.setDof('Psi', []); % Potential
            obj.setDof('Q', []); % Electric field
            obj.setCoefficient('T0', []); % Temperature parameter
            obj.setCoefficient('rhoi', []); % Ion density coefficient
            obj.setCoefficient('rhoInf', []); % Density equilibrium
            obj.setCoefficient('phiInf', []); % Potential equilibrium
            obj.setCoefficient('sqrtRhoInf', []); % Square root of density equilibrium
            obj.setCoefficient('EInf', []); % eletric equilibrium
            obj.setHistory('time', []); % Time history
            obj.setHistory('mass', []); % Mass
            obj.setHistory('momentum', []); % Momentum
            obj.setHistory('kineticEnergy', []); % Kinetic Energy
            obj.setHistory('potentialEnergy', []); % Potential Energy
            obj.setHistory('totalEnergy', []); % Total Energy = Kinetic Energy + Potential Energy
            obj.setHistory('L2Entropy', []); % |f-\rho M|
            obj.setHistory('L2FDistance', []); % |f-f_\infty|
            obj.setHistory('L2RhoDistance', []); % |\rho-\rho_\infty|
        end

        function bbox = get.VBBox(obj)
            % GET.VBBox Returns the velocity bounding box.

            bbox = obj.VDisc.Domain.BBox;
        end

        function n = get.NXDofs(obj)
            % GET.NXDofs Returns the number of spatial degrees of freedom.

            n = obj.XDisc.NGlobalDofs;
        end

        function n = get.NVDofs(obj)
            % GET.NVDofs Returns the number of velocity degrees of freedom.

            n = obj.VDisc.NDofs;
        end

        function newObj = refine(obj, nLevels)
            % REFINE Create refined Hermite state.
            %
            %   newObj = refine(obj, nLevels) creates a refined Hermite
            %   state by refining the spatial mesh by 2^nLevels in each
            %   direction and doubling the Hermite mode count. Temperature
            %   and basis normalization are preserved; coefficients are not
            %   transferred, since a convergence run initializes each level.

            arguments
                obj mdemat.application.plasma.ApHermiteState
                nLevels{mustBeNonnegative, mustBeInteger}
            end

            newXDisc = obj.XDisc.refine(nLevels);
            oldVElement = obj.VDisc;
            newNVDofs = oldVElement.NDofs * 2;
            newT0 = oldVElement.Basis.Rhs.Temperature;
            newVElement = mdemat.common.spm.hermiteSpace(1, newNVDofs, temperature= newT0);
            newVDisc = newVElement;
            newObj=obj.copy();newObj.XDisc=newXDisc;newObj.VDisc=newVDisc;newObj.clearNumericValues();
        end

        function F = distribution(obj, xRef, v)
            % DISTRIBUTION Compute distribution function.
            %
            %   F = distribution(obj, xRef, v) computes the distribution
            %   function at reference points @a xRef with velocity @a v.

            arguments
                obj mdemat.application.plasma.ApHermiteState
                xRef{mustBeNumeric}
                v{mustBeNumeric}
            end

            sqrtRhoInf = obj.Coefs.sqrtRhoInf;
            D = obj.Dofs.D;
            sqrtRhoInf = obj.XDisc.eval(xRef, sqrtRhoInf); % (nx*nq, 1)
            D = obj.XDisc.eval(xRef, D); % (nx*nq, nh)
            C = sqrtRhoInf .* D;
            F = obj.VDisc.eval(v, C.'); % (nx*nq, nv)
        end

        function F = equilibrium(obj, xRef, v)
            % EQUILIBRIUM Compute equilibrium.
            %
            %   F = equilibrium(obj, xRef, v) computes the equilibrium at
            %   reference points @a xRef with velocity @a v.

            arguments
                obj mdemat.application.plasma.ApHermiteState
                xRef {mustBeNumeric}
                v {mustBeNumeric}    
            end

            % DInf = zeros(size(obj.Dofs.D));
            % DInf(:, 1) = obj.Coefs.sqrtRhoInf;
            % DInf = obj.XDisc.eval(xRef, DInf);
            % F = obj.VDisc.eval(v, DInf.');
            rhoInf = obj.XDisc.eval(xRef, obj.Coefs.rhoInf);
            M = obj.VDisc.Basis.Rhs.eval(v); % (1,nv)
            F = rhoInf .* M;
        end

        function obj = updateHistory(obj, t)
            % UPDATEHISTORY Integrate physical samples, never products of DOFs.
            % D are coefficients of f=sqrt(rhoInf)*M_T*sum D_k He_k/sqrt(k!).
            % The field diagnostic retains the scaled convention int E^2/(2*T).
            arguments
                obj mdemat.application.plasma.ApHermiteState
                t (1, 1) {mustBeNumeric, mustBeReal, mustBeFinite}
            end
            space = obj.XDisc;
            if isempty(space.Element.Recipe)
                % Preserve the established expansion quadrature contract.
                volume = space.Element.Volume;
                reference = volume.Nodes;
                determinants = abs(space.Mesh.computeElementJacobianDeterminants());
                if isscalar(determinants)
                    determinants = repmat(determinants,space.NMeshElements,1);
                end
                weights = kron(determinants(:),volume.Weights(:));
            else
                % Native interval elements own a recipe, not an Integrator.
                % The AP field energy has degree at most 4*p; Hermite
                % energies have degree at most 2*p in each affine cell.
                plan = mdemat.common.fem.samplingPlan(space,2*space.Element.Degree+1);
                reference = plan.Nodes;
                weights = plan.Weights(:);
            end
            values = space.eval(reference, obj.Dofs.D);
            equilibriumScale = space.eval(reference, obj.Coefs.sqrtRhoInf);
            coefficients = values.*equilibriumScale;
            density = coefficients(:, 1);
            firstMoment = zeros(size(density));
            secondMode = zeros(size(density));
            if size(values, 2) >= 2
                firstMoment = coefficients(:, 2);
            end
            if size(values, 2) >= 3
                secondMode = coefficients(:, 3);
            end
            temperature = obj.Coefs.T0;
            field = sqrt(temperature)*equilibriumScale.*space.eval(reference, obj.Dofs.Q);
            kinetic = temperature/2*(weights.'*(density+sqrt(2)*secondMode));
            potential = weights.'*abs(field).^2/(2*temperature);
            distance = values;
            distance(:, 1) = distance(:, 1)-equilibriumScale;
            squaredDistance = weights.'*abs(distance).^2;

            history = obj.History;
            history.time(end+1) = t;
            history.mass(end+1) = weights.'*density;
            history.momentum(end+1) = sqrt(temperature)*(weights.'*firstMoment);
            history.kineticEnergy(end+1) = kinetic;
            history.potentialEnergy(end+1) = potential;
            history.totalEnergy(end+1) = kinetic+potential;
            history.L2Entropy(end+1) = sqrt(sum(squaredDistance(2:end)));
            history.L2RhoDistance(end+1) = sqrt(squaredDistance(1));
            history.L2FDistance(end+1) = sqrt(sum(squaredDistance));
            obj.History = history;
        end
    end

    methods
        function record = snapshot(obj, options)
            %SNAPSHOT Preserve physical state parameters; never persist derived caches.
            arguments
                obj mdemat.application.plasma.ApHermiteState
                options.omitCallbacks (1, 1) logical = false
            end
            record = snapshot@mdemat.custom.execution.KineticState(obj, ...
                omitCallbacks=options.omitCallbacks);
            record.kind = 'ap-hermite';
        end
    end

    methods (Access = protected)
        function validateRecordData(obj)
            if ~isscalar(obj.XDisc) || ~isa(obj.XDisc, 'mdemat.common.fem.Space') || ...
                    ~isscalar(obj.VDisc) || ~isa(obj.VDisc, 'mdemat.common.spm.SpectralSpace')
                error('mdemat:persistence:InvalidState', ...
                    'Physical state representation types do not match this owner.');
            end
            validateRecordData@mdemat.custom.execution.SpatialState(obj);
            if ~all(isfield(obj.Dofs, {'D', 'Psi', 'Q'})) || ...
                    ~all(isfield(obj.Coefs, {'T0', 'rhoi', 'rhoInf', 'phiInf', 'sqrtRhoInf', 'EInf'})) || ...
                    ~all(isfield(obj.History, {'time', 'mass', 'momentum', 'kineticEnergy', ...
                    'potentialEnergy', 'totalEnergy', 'L2Entropy', 'L2FDistance', 'L2RhoDistance'}))
                error('mdemat:persistence:InvalidState', 'Required physical state slots are missing.');
            end
            if ~isempty(obj.Dofs.D) && ...
                    (~ismatrix(obj.Dofs.D) || size(obj.Dofs.D, 2) ~= obj.NVDofs)
                error('mdemat:persistence:InvalidState', 'Invalid D coefficient axes.');
            end
            if ~isempty(obj.Dofs.Psi) && ...
                    (~ismatrix(obj.Dofs.Psi) || size(obj.Dofs.Psi, 2) ~= 1)
                error('mdemat:persistence:InvalidState', 'Invalid Psi coefficient axes.');
            end
            if ~isempty(obj.Dofs.Q) && ...
                    (~ismatrix(obj.Dofs.Q) || size(obj.Dofs.Q, 2) ~= obj.nXDims)
                error('mdemat:persistence:InvalidState', 'Invalid Q coefficient axes.');
            end
            if ~isempty(obj.Coefs.T0) && (~isnumeric(obj.Coefs.T0) || ...
                    ~isreal(obj.Coefs.T0) || ~isscalar(obj.Coefs.T0) || ...
                    ~isfinite(obj.Coefs.T0) || obj.Coefs.T0 <= 0)
                error('mdemat:persistence:InvalidState', 'Temperature must be a positive finite scalar.');
            end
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
            obj = mdemat.application.plasma.ApHermiteState.fromRecord(record, callbacks=options.callbacks);
        end

        function obj = fromRecord(record, options)
            arguments
                record (1, 1) struct
                options.callbacks (1, 1) struct = struct()
            end
            record = mdemat.custom.execution.State.validateRecord(record, 'ap-hermite');
            record = mdemat.custom.execution.State.bindCallbacks(record, options.callbacks);
            if ~isempty(fieldnames(record.parameters))
                error('mdemat:persistence:InvalidState', 'Unexpected state parameters.');
            end
            [xDisc, vDisc] = mdemat.custom.execution.SpatialState.restoreSpaces(record, true);
            obj = mdemat.application.plasma.ApHermiteState(xDisc, vDisc);
            obj.restoreRecordData(record);
            obj.validateRecordData();
        end
    end
end
