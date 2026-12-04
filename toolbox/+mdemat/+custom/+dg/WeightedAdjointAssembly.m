classdef WeightedAdjointAssembly < mdemat.custom.dg.AdjointAssembly
    % FINITEELEMENTWEIGHTEDADJOINTASSEMBLY Assembly for weighted finite
    % element adjoint operator pairs.
    %
    %   WeightedAdjointAssembly implements assembly operations
    %   for weighted finite element adjoint operator pairs. These operators
    %   generalize the standard adjoint assembly to support spatially
    %   varying weight functions. The forward operator is defined as
    %   \f$ Au = ca(x)\partial_x(u/a(x)) \f$ and the adjoint operator as
    %   \f$ A^*u = -c\partial_x(a(x)u)/a(x) \f$, where @a a(x) is a
    %   finite real nonzero weight function and @a c is a finite real scalar.
    %   This pair is defined in one dimension with the ordinary L2 inner
    %   product; a is a multiplicative gauge, not an asserted SPD metric.
    %   Callable weights require an explicit dWeight, including zero.
    %
    %   The class handles both periodic and Dirichlet boundary conditions
    %   with various penalty formulations inherited from the parent class.
    %   The weighted formulation preserves adjoint consistency while
    %   allowing for spatially varying coefficients that arise in problems
    %   with non-uniform material properties or coordinate transformations.
    %
    %   The assembly process combines volume integrals from the divergence
    %   theorem with flux integrals across element interfaces, incorporating
    %   the weight function @a a(x) and its derivatives appropriately.
    %
    % See also:
    %   mdemat.custom.dg.AdjointAssembly,
    %   mdemat.common.fem.scatterMatrix

    methods
        function obj = WeightedAdjointAssembly(space, bcType, penaltyType)
            % FINITEELEMENTWEIGHTEDADJOINTASSEMBLY Constructor for weighted
            % adjoint assembly.
            %
            %   Creates a weighted adjoint assembly object with specified
            %   boundary conditions and penalty formulation. Inherits all
            %   configuration from the parent AdjointAssembly
            %   class.

            arguments
                space mdemat.common.fem.Space
                bcType{mustBeMember(bcType, {'periodic', 'dirichlet'})}
                penaltyType{mustBePenaltyType(penaltyType)}
            end

            assert(space.NDims==1,'mdemat:fem:WeightedOperatorDimension', ...
                'This weighted adjoint pair is defined for one physical dimension.');
            obj@mdemat.custom.dg.AdjointAssembly(space, bcType, penaltyType);
        end

        function G = assembleWeightedPair(obj, field, weight, options)
            % ASSEMBLEWEIGHTEDPAIR Assemble the weighted adjoint operator matrix.
            %
            %   G = assembleWeightedPair(obj, field, weight) constructs the global
            %   weighted adjoint operator matrix by combining volume and
            %   flux contributions with the spatially varying weight
            %   function @a weight(x). The @a field parameter specifies the
            %   constant @a c in the operator definition.
            %
            %   G = assembleWeightedPair(obj, field, weight, args=args) constructs
            %   the global weighted adjoint operator with additional
            %   arguments @a args passed to the weight function evaluation.
            %
            %   G = assembleWeightedPair(obj, field, weight, dWeight=dWeight)
            %   uses the analytical derivative @a dWeight of the weight
            %   function for accurate volume integral assembly via the
            %   product rule.

            arguments
                obj mdemat.custom.dg.WeightedAdjointAssembly
                field (1,1) double {mustBeReal,mustBeFinite}
                weight {mustBeA(weight, {'numeric','function_handle'})}
                options.dWeight {mustBeA(options.dWeight, {'numeric','function_handle'})} = []
                options.args = {}
            end
            guard=obj.beginAssembly(); %#ok<NASGU>


            nd = obj.Space.NDims;

            derivative = options.dWeight;
            if isempty(derivative)
                assert(isnumeric(weight) && isscalar(weight), ...
                    'mdemat:fem:MissingWeightDerivative', ...
                    'A callable weight requires an explicit dWeight; use zero for a constant weight.');
                derivative = 0;
            end
            if ~isempty(obj.Space.Element.Recipe)
                G=obj.assembleWeightedRecipeMatrix(field,weight,derivative,options.args);return
            end
            GV = obj.assembleWeightedVolumeMatrix(field, weight, derivative, options.args{:});
            GF = obj.assembleWeightedFluxMatrix(field, weight, options.args{:});

            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs)}, 1, nd)}, 2, 2);
            for d = 1:nd
                G{1, 2}{d} = GF{1, 2}{d} - GV{1, 2}{d};
                G{2, 1}{d} = GF{2, 1}{d} - GV{2, 1}{d};
                G{1, 1}{d} = GF{1, 1}{d};
            end
        end

        function G = assembleWeightedBoundaryPair(obj, field, weight, func, options)
            % ASSEMBLEWEIGHTEDBOUNDARYPAIR Assemble the weighted adjoint operator vector.
            %
            %   G = assembleWeightedBoundaryPair(obj, field, weight, func) constructs the
            %   right-hand side vector for weighted adjoint problems with
            %   Dirichlet boundary conditions using boundary function @a
            %   func and weight function @a weight(x).
            %
            %   G = assembleWeightedBoundaryPair(obj, field, weight, func, options) allows
            %   additional arguments to be passed to function evaluation
            %   through @a options.args.

            arguments
                obj mdemat.custom.dg.WeightedAdjointAssembly
                field (1,1) double {mustBeReal,mustBeFinite}
                weight {mustBeA(weight, {'numeric','function_handle'})}
                func{mustBeA(func, 'function_handle')}
                options.args = {}
            end
            guard=obj.beginAssembly(); %#ok<NASGU>


            if ~isempty(obj.Space.Element.Recipe)
                G=obj.assembleWeightedRecipeVector(field,weight,func,options.args);return
            end
            if strcmpi(obj.BcType, 'periodic')
                G = sparse(obj.Space.NGlobalDofs,1);
                return;
            end

            nd = obj.Space.NDims;

            GF = obj.assembleWeightedFluxVector(field, weight, func, options.args{:});

            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,1)}, 1, nd)}, 2, 2);
            for d = 1:nd
                G{1, 1}{d} = GF{1, 1}{d};
                G{2, 1}{d} = G{2, 1}{d} + GF{2, 1}{d};
            end
        end
    end

    methods (Access = protected)
        function G=assembleWeightedRecipeMatrix(obj,field,weight,derivative,args)
            G=mdemat.custom.dg.recipeWeightedAdjoint(obj.Space,obj.BcType,obj.PenaltyType, ...
                field,weight,derivative,obj.FluxDirection,args=args,penalty=@obj.recipePenalty);
        end
        function G=assembleWeightedRecipeVector(obj,field,weight,func,args)
            G=mdemat.custom.dg.recipeWeightedAdjoint(obj.Space,obj.BcType,obj.PenaltyType, ...
                field,weight,0,obj.FluxDirection,func=func,args=args,penalty=@obj.recipePenalty);
        end

        function G = assembleWeightedVolumeMatrix(obj, field, weight, dWeight, varargin)
            % ASSEMBLECONSTANTVOLUMEMATRIX Assemble volume matrix for
            % weighted adjoint operator with constant field.
            %
            %   G = assembleWeightedVolumeMatrix(obj, field, weight, dWeight)
            %   assembles the volume contribution to the weighted adjoint
            %   operator matrix with constant @a field and spatially varying
            %   @a weight function. Uses integration by parts with the product
            %   rule to correctly handle ∂ₓ(au) and ∂ₓ(u/a) terms.
            %
            %   For (1,2): -c (∫ (∂ₓv)·u dx - ∫ v·u·(∂ₓa)/a dx)
            %   For (2,1): +c (∫ (∂ₓv)·u dx + ∫ v·u·(∂ₓa)/a dx)

            %< Sizes
            nd = obj.Space.NDims;
            ne = obj.Space.NMeshElements;
            nl = obj.Space.NLocalDofs;
            nq = obj.Space.Element.Volume.NPoints;

            %< Inverse of Jacobian and determinant
            invJ = obj.Space.Mesh.computeElementInverseJacobians(); % (nd, nd, ne)

            %< Evaluate weight function a(x) at quadrature points
            xRef = obj.Space.Element.Volume.Nodes;
            a = obj.Space.feval(weight, xRef, args=varargin);
            a = reshape(a, nq, ne);
            validateWeight(a); % (nq, ne)

            %< Integration data
            W0 = obj.Space.Element.Volume.Weights; % (nq,)
            V = conj(obj.Space.Element.Volume.Partials{1}); % (nl, nq, nd)
            U = obj.Space.Element.Volume.Values; % (nl, nq)

            %< Initialization
            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs)}, 1, nd)}, 2, 2);

            %< Assemble (1, 2) component: A*u = -c∂_x(au)/a
            % Weak form: -c(∫ (∂ₓv)·u dx - ∫ v·u·(∂ₓa)/a dx)

            % Standard term: ∫ (∂ₓv)·u dx
            % Vectorized: R1(:,:,d) = Vd * diag(W0) * U'
            R1 = pagemtimes(V.*reshape(W0,1,[]), U.'); % (nl, nl, nd)
            R1 = obj.Space.Element.solveMoments(R1); % (nl, nl, nd)

            % Correction term with ∂ₓa if provided
            if ~isempty(dWeight)
                dAdx = obj.Space.feval(dWeight, xRef, args=varargin);
                dAdx = reshape(dAdx, nq, ne);
                assert(isreal(dAdx) && all(isfinite(dAdx),'all'), ...
                    'mdemat:fem:WeightDerivative', 'Weight derivatives must be finite real scalar samples.'); % (nq, ne)

                % Vectorized: ∫ v·u·(∂ₓa)/a dx
                % weights: (nq, ne) - include detJ for volume integral
                weights = W0(:) .* (dAdx ./ a);
                % U: (nl, nq), weights: (nq, ne) -> broadcast and compute
                % R2(:,:,ei) = U * diag(weights(:,ei)) * U'
                % = sum_q U(:,q) * weights(q,ei) * U(:,q)'
                Uw = reshape(conj(U), nl, nq, 1) .* reshape(weights, 1, nq, ne); % (nl, nq, ne)
                R2 = pagemtimes(Uw, U.'); % (nl, nl, ne)
                R2 = obj.Space.Element.solveMoments(R2);
            else
                R2 = zeros(nl, nl, ne);
            end

            % Apply inverse Jacobian transformation to both R1 and R2
            % Following the pattern from AdjointAssembly

            % Transform R1: L = reshape(R, [], nd) * reshape(invJ, nd, [])
            L1 = reshape(R1, [], nd) * reshape(invJ, nd, []); % (nl^2, nd*ne)
            L1 = reshape(L1, nl, nl, nd, ne); % (nl, nl, nd, ne)

            % Transform R2 if dWeight provided
            if ~isempty(dWeight)
                L = L1 - reshape(R2, nl, nl, 1, ne);
            else
                L = L1;
            end

            for d = 1:nd
                Ld = reshape(L(:, :, d, :), nl, nl, ne);
                G{1, 2}{d} = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,Ld)) * (-field);
            end

            %< Assemble (2, 1) component: Au = ca∂_x(u/a)
            % Weak form: +c (∫ (∂ₓv)·u dx + ∫ v·u·(∂ₓa)/a dx)
            if ~isempty(dWeight)
                L = L1 + reshape(R2, nl, nl, 1, ne);
            else
                L = L1;
            end

            % Reuse L from (1,2) component (already computed above)
            for d = 1:nd
                Ld = reshape(L(:, :, d, :), nl, nl, ne);
                G{2, 1}{d} = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,Ld)) * field;
            end
        end

        function G = assembleWeightedFluxMatrix(obj, field, weight, varargin)
            % ASSEMBLECONSTANTFLUXMATRIX Assemble flux contribution to
            % weighted adjoint matrix with constant field.
            %
            %   G = assembleWeightedFluxMatrix(obj, field, weight)
            %   assembles flux contributions for the weighted adjoint
            %   operator with constant @a field, incorporating the weight
            %   function @a weight(x) in
            %   the flux terms.

            nd = obj.Space.NDims;
            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs)}, 1, nd)}, 2, 2);

            EII = obj.Space.Mesh.getInternalElements();
            for LFI = 1:obj.Space.Element.NFluxes
                if isempty(EII), break; end
                GF = obj.assembleWeightedInternalFluxMatrix(weight, EII, LFI, varargin{:});
                for d = 1:nd
                    G{1, 2}{d} = G{1, 2}{d} + GF{1, 2}{d};
                    G{2, 1}{d} = G{2, 1}{d} + GF{2, 1}{d};
                    G{1, 1}{d} = G{1, 1}{d} + GF{1, 1}{d};
                end
            end

            EIB = obj.Space.Mesh.getBoundaryElements();
            for LFI = 1:obj.Space.Element.NFluxes
                EI = obj.Space.Mesh.findInternalElements(EIB, LFI);
                if ~isempty(EI)
                    GF = obj.assembleWeightedInternalFluxMatrix(weight, EI, LFI, varargin{:});
                    for d = 1:nd
                        G{1, 2}{d} = G{1, 2}{d} + GF{1, 2}{d};
                        G{2, 1}{d} = G{2, 1}{d} + GF{2, 1}{d};
                        G{1, 1}{d} = G{1, 1}{d} + GF{1, 1}{d};
                    end
                end

                EI = obj.Space.Mesh.findBoundaryElements(EIB, LFI);
                if ~isempty(EI)
                    switch obj.BcType
                        case 'periodic'
                            GF = obj.assembleWeightedInternalFluxMatrix(weight, EI, LFI, varargin{:});
                        case 'dirichlet'
                            GF = obj.assembleWeightedBoundaryFluxMatrix(weight, EI, LFI, varargin{:});
                    end
                    for d = 1:nd
                        G{1, 2}{d} = G{1, 2}{d} + GF{1, 2}{d};
                        G{2, 1}{d} = G{2, 1}{d} + GF{2, 1}{d};
                        G{1, 1}{d} = G{1, 1}{d} + GF{1, 1}{d};
                    end
                end
            end

            %< Apply constant field coefficient
            % A* has negative sign: A*u = -c∂_x(au)/a
            % A has positive sign: Au = ca∂_x(u/a)
            for d = 1:nd
                G{1, 2}{d} = G{1, 2}{d} * (-field);
                G{2, 1}{d} = G{2, 1}{d} * field;
                G{1, 1}{d} = G{1, 1}{d} * (-field);
            end
        end

        function G = assembleWeightedInternalFluxMatrix(obj, weight, EI, LFI, varargin)
            % ASSEMBLECONSTANTINTERNALFLUXMATRIX Assemble internal flux
            % contributions for weighted adjoint operator.
            %
            %   (1,2) component assembles A*: A*u = -c∂_x(au)/a
            %   Flux term: (v/a)·n{{au}} (field coefficient applied at final stage)
            %
            %   (2,1) component assembles A: Au = ca∂_x(u/a)
            %   Flux term: v·a·n{{u/a}} (field coefficient applied at final stage)

            %< Sizes
            nd = obj.Space.NDims;
            ne = length(EI);
            nq = obj.Space.Element.Flux(LFI).NPoints;

            %< Outward normal vectors
            normal = obj.Space.Mesh.computeOutwardNormals(EI, LFI); % (nd, ne)

            %< Face scaling factors
            ratio = obj.Space.Mesh.computeFaceScalingFactors(EI, LFI); % (ne,)
            ratio = reshape(ratio, 1, []);

            %< Determine side
            direction = obj.FluxDirection; % (nd, 1)
            side = sign(sum(direction.*normal, 1)); % (1, ne)

            %< Penalty parameters
            P = obj.computeInternalFluxPenalty(side, ratio);

            %< Evaluate weight at flux quadrature points
            xRef = obj.Space.Element.Flux(LFI).Nodes;
            a = obj.Space.feval(weight, xRef, EI=EI, args=varargin);
            a = reshape(a, nq, ne);
            validateWeight(a); % (nq, ne)

            %< Test basis values and weights
            V = conj(obj.Space.Element.Flux(LFI).Values); % (nl, nq)
            W0 = obj.Space.Element.Flux(LFI).Weights; % (nq,)

            %< Initialization
            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs)}, 1, nd)}, 2, 2);

            %< Interior contribution
            U = obj.Space.Element.Flux(LFI).Values; % (nl, nq)

            % (1,2) A*: Test by 1/a, trial by a
            Vw = V ./ reshape(a, 1, nq, ne); % (nl, nq, ne)
            Uw = U .* reshape(a, 1, nq, ne); % (nl, nq, ne)
            L12 = pagemtimes(Vw.*reshape(W0,1,[]), pagetranspose(Uw)); % (nl, nl, ne)
            L12 = obj.Space.Element.solveMoments(L12); % (nl, nl, ne)

            % (2,1) A: Test by a, trial by 1/a
            Vw = V .* reshape(a, 1, nq, ne); % (nl, nq, ne)
            Uw = U ./ reshape(a, 1, nq, ne); % (nl, nq, ne)
            L21 = pagemtimes(Vw.*reshape(W0,1,[]), pagetranspose(Uw)); % (nl, nl, ne)
            L21 = obj.Space.Element.solveMoments(L21); % (nl, nl, ne)

            % (1,1) A* penalty: Both by 1/a
            Vw = V ./ reshape(a, 1, nq, ne); % (nl, nq, ne)
            Uw = U ./ reshape(a, 1, nq, ne); % (nl, nq, ne)
            L11 = pagemtimes(Vw.*reshape(W0,1,[]), pagetranspose(Uw)); % (nl, nl, ne)
            L11 = obj.Space.Element.solveMoments(L11); % (nl, nl, ne)

            for d = 1:nd
                %< (1, 2) component
                C = reshape(ratio .* normal(d, :), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L12.*C, testElements=EI, trialElements=EI));
                G{1, 2}{d} = G{1, 2}{d} + A / 2;
                C = reshape(ratio .* normal(d, :) .* P{1, 2}, 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L12.*C, testElements=EI, trialElements=EI));
                G{1, 2}{d} = G{1, 2}{d} - A;

                %< (2, 1) component
                C = reshape(ratio .* normal(d, :), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L21.*C, testElements=EI, trialElements=EI));
                G{2, 1}{d} = G{2, 1}{d} + A / 2;
                C = reshape(ratio .* normal(d, :) .* P{2, 1}, 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L21.*C, testElements=EI, trialElements=EI));
                G{2, 1}{d} = G{2, 1}{d} - A;

                %< (1, 1) component
                C = reshape(ratio .* normal(d, :) .* P{1, 1}, 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L11.*C, testElements=EI, trialElements=EI));
                G{1, 1}{d} = G{1, 1}{d} - A;
            end

            %< Exterior contribution
            padding='empty';
            if strcmp(obj.BcType,'periodic'), padding='wrap'; end
            [NEI, NLFI] = obj.Space.Mesh.findNeighborElements(EI, LFI, padding);
            [U, ~, physicalNeighbor] = mdemat.common.fem.neighborTraceValues( ...
                obj.Space, EI, LFI, NEI, NLFI);
            if isnumeric(weight), aNeighbor=weight;
            else, aNeighbor=weight(physicalNeighbor,varargin{:}); end
            if isscalar(aNeighbor),aNeighbor=repmat(aNeighbor,nq*ne,1);end
            assert(isnumeric(aNeighbor) && numel(aNeighbor)==nq*ne, ...
                'mdemat:common:fem:WeightedAdjointAssembly:InvalidWeight', ...
                'A scalar weight sample is required per aligned trace point.');
            aNeighbor=reshape(aNeighbor,nq,ne);
            validateWeight(aNeighbor);

            %  (current) (neighbor)
            % (1,2) A*: Test by 1/a (current), trial by a (neighbor)
            Vw = V ./ reshape(a, 1, nq, ne); % (nl, nq, ne)
            Uw = U .* reshape(aNeighbor, 1, nq, ne); % (nl, nq, ne)
            L12 = pagemtimes(Vw.*reshape(W0,1,[]), pagetranspose(Uw)); % (nl, nl, ne)
            L12 = obj.Space.Element.solveMoments(L12); % (nl, nl, ne)
            % (2,1) A: Test by a (current), trial by 1/a (neighbor)
            Vw = V .* reshape(a, 1, nq, ne); % (nl, nq, ne)
            Uw = U ./ reshape(aNeighbor, 1, nq, ne); % (nl, nq, ne)
            L21 = pagemtimes(Vw.*reshape(W0,1,[]), pagetranspose(Uw)); % (nl, nl, ne)
            L21 = obj.Space.Element.solveMoments(L21); % (nl, nl, ne)
 
            % (1,1) A* penalty: Both by 1/a (current for test, neighbor for trial)
            Vw = V ./ reshape(a, 1, nq, ne); % (nl, nq, ne)
            Uw = U ./ reshape(aNeighbor, 1, nq, ne); % (nl, nq, ne)
            L11 = pagemtimes(Vw.*reshape(W0,1,[]), pagetranspose(Uw)); % (nl, nl, ne)
            L11 = obj.Space.Element.solveMoments(L11); % (nl, nl, ne)

            for d = 1:nd
                %< (1, 2) component
                C = reshape(ratio .* normal(d, :), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L12.*C, testElements=EI, trialElements=NEI));
                G{1, 2}{d} = G{1, 2}{d} + A / 2;
                C = reshape(ratio .* normal(d, :) .* P{1, 2}, 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L12.*C, testElements=EI, trialElements=NEI));
                G{1, 2}{d} = G{1, 2}{d} + A;

                %< (2, 1) component
                C = reshape(ratio .* normal(d, :), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L21.*C, testElements=EI, trialElements=NEI));
                G{2, 1}{d} = G{2, 1}{d} + A / 2;
                C = reshape(ratio .* normal(d, :) .* P{2, 1}, 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L21.*C, testElements=EI, trialElements=NEI));
                G{2, 1}{d} = G{2, 1}{d} + A;

                %< (1, 1) component
                C = reshape(ratio .* normal(d, :) .* P{1, 1}, 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L11.*C, testElements=EI, trialElements=NEI));
                G{1, 1}{d} = G{1, 1}{d} + A;
            end
        end

        function G = assembleWeightedBoundaryFluxMatrix(obj, weight, EI, LFI, varargin)
            % ASSEMBLECONSTANTBOUNDARYFLUXMATRIX Assemble boundary flux
            % matrix for weighted adjoint operator.
            %
            %   (1,2) for A*: boundary flux with weight 1/a for test, a for trial
            %   Field coefficient applied at final assembly stage.

            %< Sizes
            nd = obj.Space.NDims;
            ne = length(EI);
            nq = obj.Space.Element.Flux(LFI).NPoints;

            %< Outward normal vectors
            normal = obj.Space.Mesh.computeOutwardNormals(EI, LFI); % (nd, ne)

            %< Face scaling factors
            ratio = obj.Space.Mesh.computeFaceScalingFactors(EI, LFI); % (ne,)
            ratio = reshape(ratio, 1, []);

            %< Determine side
            direction = obj.FluxDirection; % (nd, 1)
            side = sign(sum(direction.*normal, 1)); % (1, ne)

            %< Penalty parameters
            P = obj.computeDirichletBoundaryFluxPenalty(side, ratio);

            %< Evaluate weight at flux quadrature points
            xRef = obj.Space.Element.Flux(LFI).Nodes;
            a = obj.Space.feval(weight, xRef, EI=EI, args=varargin);
            a = reshape(a, nq, ne);
            validateWeight(a); % (nq, ne)

            %< Test basis values and weights
            V = conj(obj.Space.Element.Flux(LFI).Values); % (nl, nq)
            W0 = obj.Space.Element.Flux(LFI).Weights; % (nq,)

            %< Initialization
            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs)}, 1, nd)}, 2, 2);

            %< Boundary contribution
            U = obj.Space.Element.Flux(LFI).Values; % (nl, nq)

            % (1,2) A*: Test by 1/a, trial by a
            Vw = V ./ reshape(a, 1, nq, ne); % (nl, nq, ne)
            Uw = U .* reshape(a, 1, nq, ne); % (nl, nq, ne)
            L12 = pagemtimes(Vw.*reshape(W0,1,[]), pagetranspose(Uw)); % (nl, nl, ne)
            L12 = obj.Space.Element.solveMoments(L12); % (nl, nl, ne)

            % (1,1) A* penalty: Both by 1/a
            Vw = V ./ reshape(a, 1, nq, ne); % (nl, nq, ne)
            Uw = U ./ reshape(a, 1, nq, ne); % (nl, nq, ne)
            L11 = pagemtimes(Vw.*reshape(W0,1,[]), pagetranspose(Uw)); % (nl, nl, ne)
            L11 = obj.Space.Element.solveMoments(L11); % (nl, nl, ne)

            for d = 1:nd
                %< (1, 2) component
                C = reshape(ratio .* normal(d, :), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L12.*C, testElements=EI, trialElements=EI));
                G{1, 2}{d} = G{1, 2}{d} + A;

                %< (1, 1) component
                C = reshape(ratio .* normal(d, :) .* P{1, 1}, 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L11.*C, testElements=EI, trialElements=EI));
                G{1, 1}{d} = G{1, 1}{d} - A;
            end
        end

        function G = assembleWeightedFluxVector(obj, field, weight, func, varargin)
            % ASSEMBLECONSTANTFLUXVECTOR Assemble flux vector for weighted
            % adjoint operator.

            nd = obj.Space.NDims;
            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,1)}, 1, nd)}, 2, 2);

            EIB = obj.Space.Mesh.getBoundaryElements();
            for LFI = 1:obj.Space.Element.NFluxes
                EI = obj.Space.Mesh.findBoundaryElements(EIB, LFI);
                if ~isempty(EI)
                    GF = obj.assembleWeightedBoundaryFluxVector(weight, func, EI, LFI, varargin{:});
                    for d = 1:nd
                        G{1, 1}{d} = G{1, 1}{d} + GF{1, 1}{d};
                        G{2, 1}{d} = G{2, 1}{d} + GF{2, 1}{d};
                    end
                end
            end

            %< Apply constant field coefficient
            % A* has negative sign: A*u = -c∂_x(au)/a
            % A has positive sign: Au = ca∂_x(u/a)
            for d = 1:nd
                G{1, 1}{d} = G{1, 1}{d} * field;
                G{2, 1}{d} = G{2, 1}{d} * field;
            end
        end

        function G = assembleWeightedBoundaryFluxVector(obj, weight, func, EI, LFI, varargin)
            % ASSEMBLECONSTANTBOUNDARYFLUXVECTOR Assemble boundary flux
            % vector for weighted adjoint operator.
            %
            %   (2,1) for A: boundary flux with weight a
            %   (1,1) jump penalty: reciprocal gauge on test and prescribed trace

            nd = obj.Space.NDims;
            nl = obj.Space.NLocalDofs;
            ne = length(EI);
            nq = obj.Space.Element.Flux(LFI).NPoints;
            normal = obj.Space.Mesh.computeOutwardNormals(EI, LFI);
            ratio = obj.Space.Mesh.computeFaceScalingFactors(EI, LFI);
            ratio = reshape(ratio, 1, []);
            direction = obj.FluxDirection;
            side = sign(sum(direction.*normal, 1));
            P = obj.computeDirichletBoundaryFluxPenalty(side, ratio);

            V = conj(obj.Space.Element.Flux(LFI).Values);
            xRef = obj.Space.Element.Flux(LFI).Nodes;

            % Evaluate weight at flux quadrature points
            a = obj.Space.feval(weight, xRef, EI=EI, args=varargin);
            a = reshape(a, nq, ne);
            validateWeight(a);

            W0 = obj.Space.Element.Flux(LFI).Weights;

            % Evaluate boundary function
            U = obj.Space.feval(func, xRef, EI=EI, args=varargin);
            U = reshape(U, nq, ne);

            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,1)}, 1, nd)}, 2, 2);
            for d = 1:nd
                % For (2,1) component (A): integrates v·a·n(u_bc/a)
                % Weight test function by a, trial function by 1/a
                L = zeros(nl, ne);
                for ei = 1:ne
                    Vw = V .* reshape(a(:, ei), 1, nq); % (nl, nq) - weight by a
                    Uw = U(:, ei) ./ a(:, ei); % (nq, 1) - weight by 1/a
                    W = W0;
                    L(:, ei) = (Vw.*W) * Uw;
                end
                L = obj.Space.Element.solveMoments(L);

                C = reshape(ratio .* normal(d, :), 1, []);
                G{2, 1}{d} = mdemat.common.fem.scatterVector(obj.Space,mdemat.common.fem.localLoadBlock(obj.Space,L.*C, testElements=EI));

                % Jump penalty acts on u/a: its prescribed trace is g/a.
                % Both the test and boundary datum therefore carry 1/a.
                L = zeros(nl, ne);
                for ei = 1:ne
                    Vw = V ./ reshape(a(:, ei), 1, nq); % (nl, nq) - weight by 1/a
                    Uw = U(:, ei) ./ a(:, ei); % Prescribed u/a trace
                    W = W0;
                    L(:, ei) = (Vw.*W) * Uw;
                end
                L = obj.Space.Element.solveMoments(L);

                C = reshape(ratio .* normal(d, :) .* P{1, 1}, 1, []);
                G{1, 1}{d} = mdemat.common.fem.scatterVector(obj.Space,mdemat.common.fem.localLoadBlock(obj.Space,L.*C, testElements=EI));
            end
        end
    end
end

function validateWeight(value)
assert(isnumeric(value) && isreal(value) && all(isfinite(value) & value~=0,'all'), ...
    'mdemat:fem:InvalidWeight', 'Weight samples must be finite, real and nonzero.');
end
