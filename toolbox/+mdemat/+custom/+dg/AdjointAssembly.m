classdef AdjointAssembly < handle
    % FINITEELEMENTADJOINTASSEMBLY Assembly for finite element adjoint
    % operator pairs.
    %
    %   AdjointAssembly implements assembly operations for
    %   finite element adjoint operator pairs. These operators arise in
    %   discontinuous Galerkin methods where adjoint consistency is
    %   required for optimal convergence rates and stability.
    %
    %   The class handles both periodic and Dirichlet boundary conditions
    %   with various penalty formulations. Penalty types are specified as a
    %   2x2 cell array: {1,1} controls jump support/scaling, {1,2} and
    %   {2,1} choose the independent G12/G21 trace biases (central/right/left),
    %   and {2,2} is reserved empty. Empty entries disable their terms.
    %
    %   The assembly process combines volume integrals from the divergence
    %   theorem with flux integrals across element interfaces,
    %   incorporating appropriate penalty terms to ensure weak enforcement
    %   of boundary conditions and inter-element continuity.
    %
    %   DifferentialForm fixes D21 mathematics independently of the element:
    %   conservative means div(A*u), with each side's own coefficient trace;
    %   advective means cellwise A_K*grad(u), for explicit constant cell pages.
    %   D12 remains the unweighted divergence. Uniform coefficients agree.
    %   The switch's scalar p11=side*tau is converted to tau*n_r before
    %   contraction. Thus the scalar jump penalty is nonnegative even when
    %   the chosen flux direction has mixed coordinate signs.
    %
    % See also:
    %   mdemat.common.fem.scatterMatrix, 
    %   mdemat.custom.dg.EllipticAssembly

    properties (SetAccess = private)
        Space
        FluxDirection % LDG choice owned by the method, not geometric data
    end

    properties (SetAccess = private)
        BcType % Boundary condition type
        PenaltyType % Penalty type specification (2x2 cell array)
        DifferentialForm % Explicit div(A*u) or cellwise A*grad(u) mathematics
    end

    properties (Access=private)
        Running = false
    end

    methods
        function obj = AdjointAssembly(space, bcType, penaltyType, options)
            % FINITEELEMENTADJOINTASSEMBLY Constructor for adjoint
            % assembly.
            %
            %   Creates an adjoint assembly object with specified boundary
            %   conditions and penalty formulation.

            arguments
                space mdemat.common.fem.Space
                bcType{mustBeMember(bcType, {'periodic', 'dirichlet'})}
                penaltyType{mustBePenaltyType(penaltyType)}
                options.differentialForm (1,1) string {mustBeMember(options.differentialForm,["conservative","advective"])} = "conservative"
            end

            obj.DifferentialForm=options.differentialForm;
            obj.Space = space;
            obj.FluxDirection = mdemat.custom.dg.chooseFluxDirection(space.Mesh);
            obj.BcType=bcType;
            obj.PenaltyType=penaltyType;
        end

        function obj = setBcType(obj, bcType)
            % SETBCTYPE Set the boundary condition type.
            %
            %   obj = setBcType(obj, bcType) validates and sets the
            %   boundary condition type for the assembly operation.

            arguments
                obj mdemat.custom.dg.AdjointAssembly
                bcType{mustBeMember(bcType, {'periodic', 'dirichlet'})}
            end

            obj.assertIdle();
            obj.BcType = bcType;
        end

        function obj = setPenaltyType(obj, penaltyType)
            % SETPENALTYTYPE Set the penalty type specification.
            %
            %   obj = setPenaltyType(obj, penaltyType) validates and sets
            %   the penalty formulation for flux terms in the discontinuous
            %   Galerkin method.

            arguments
                obj mdemat.custom.dg.AdjointAssembly
                penaltyType{mustBePenaltyType(penaltyType)}
            end

            obj.assertIdle();
            obj.PenaltyType = penaltyType;
        end

        function G = assemblePair(obj, field, options)
            % ASSEMBLEPAIR Assemble the adjoint operator matrix.
            %
            %   G = assemblePair(obj, field) constructs the global
            %   adjoint operator matrix by combining volume and flux
            %   contributions with appropriate penalty terms.
            %
            %   G = assemblePair(obj, field, args=args) constructs 
            %   the global adjoint operator with spatially varying 
            %   field and @a args passed to @a field.

            arguments
                obj mdemat.custom.dg.AdjointAssembly
                field{mustBeA(field, {'numeric', 'function_handle'})}
                options.args = {}
            end
            obj.validateDifferentialForm(field);
            guard=obj.beginAssembly(); %#ok<NASGU>


            if ~isempty(obj.Space.Element.Recipe)
                G=obj.assembleRecipeMatrix(field,options.args);return
            end
            nd = obj.Space.NDims;

            if isa(field, 'function_handle')
                GV = obj.assemblePointwiseVolumeMatrix(field, options.args{:});
                GF = obj.assemblePointwiseFluxMatrix(field, options.args{:});
            else
                field = mdemat.custom.dg.cellCoefficientPages(field,[nd,nd],obj.Space.NMeshElements);
                GV = obj.assembleConstantVolumeMatrix(field);
                GF = obj.assembleConstantFluxMatrix(field);
            end

            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs)}, 1, nd)}, 2, 2);
            for d = 1:nd
                G{1, 2}{d} = GF{1, 2}{d} - GV{1, 2}{d};
                G{2, 1}{d} = GF{2, 1}{d} - GV{2, 1}{d};
                G{1, 1}{d} = GF{1, 1}{d};
            end
        end

        function G = assembleBoundaryPair(obj, field, func, options)
            % ASSEMBLEBOUNDARYPAIR Assemble the adjoint operator vector.
            %
            %   G = assembleBoundaryPair(obj, func) constructs the right-hand
            %   side vector for adjoint problems with Dirichlet boundary
            %   conditions using boundary function @a func.
            %
            %   G = assembleBoundaryPair(obj, func, options) allows additional
            %   arguments to be passed to function evaluation through @a
            %   options.args.

            arguments
                obj mdemat.custom.dg.AdjointAssembly
                field{mustBeA(field, {'numeric', 'function_handle'})}
                func{mustBeA(func, 'function_handle')}
                options.mode = ''
                options.args = {}
            end
            obj.validateDifferentialForm(field);
            guard=obj.beginAssembly(); %#ok<NASGU>


            if ~isempty(obj.Space.Element.Recipe)
                G=obj.assembleRecipeVector(field,func,options.mode,options.args);return
            end
            if strcmpi(obj.BcType, 'periodic')
                G = sparse(obj.Space.NGlobalDofs,1);
                return;
            end

            nd = obj.Space.NDims;

            if isa(field, 'function_handle')
                G = obj.assemblePointwiseFluxVector(field, func, options.mode, options.args{:});
            else
                field = mdemat.custom.dg.cellCoefficientPages(field,[nd,nd],obj.Space.NMeshElements);
                G = obj.assembleConstantFluxVector(field, func, options.mode, options.args{:});
            end
        end
    end

    methods (Access = protected)
        function validateDifferentialForm(obj,field)
            if obj.DifferentialForm=="advective"&&isa(field,'function_handle')
                error('mdemat:dg:DifferentialForm', ...
                    'Advective coefficients require explicit cell pages; callable coefficients use the conservative method.');
            end
        end
        function guard=beginAssembly(obj)
            obj.assertIdle();obj.Running=true;
            guard=onCleanup(@()obj.endAssembly());
        end
        function assertIdle(obj)
            if obj.Running,error('mdemat:dg:AssemblyRunning','An active assembly cannot be reconfigured or reentered.');end
        end

        function G=assembleRecipeMatrix(obj,field,args)
            % Conservative physical-dual backend; the actual penalty phase
            % is shared with retained compiled-cell assembly.
            G=mdemat.custom.dg.recipeAdjoint(obj.Space,obj.BcType,obj.PenaltyType, ...
                field,obj.FluxDirection,args=args,penalty=@obj.recipePenalty,differentialForm=obj.DifferentialForm);
        end
        function G=assembleRecipeVector(obj,field,func,mode,args)
            G=mdemat.custom.dg.recipeAdjoint(obj.Space,obj.BcType,obj.PenaltyType, ...
                field,obj.FluxDirection,func=func,mode=mode,args=args,penalty=@obj.recipePenalty,differentialForm=obj.DifferentialForm);
        end
        function [p11,p12,p21]=recipePenalty(obj,side,ratio,boundary)
            if boundary,P=obj.computeDirichletBoundaryFluxPenalty(side,ratio);
            else,P=obj.computeInternalFluxPenalty(side,ratio);end
            p11=P{1,1};p12=P{1,2};p21=P{2,1};
        end
        function P = computeInternalFluxPenalty(obj, side, ratio)
            % COMPUTEINTERNALFLUXPENALTY Compute penalty parameters for
            % internal fluxes.
            %
            %   P = computeInternalFluxPenalty(obj, side, ratio) computes
            %   penalty coefficients for internal flux terms based on the
            %   flow direction @a side and face scaling factors @a ratio.
            %   Returns penalty structure @a P for discontinuous Galerkin
            %   stabilization.

            PT = obj.PenaltyType;

            switch PT{1, 1}
                case 'all'
                    beta = 1;
                case 'allw'
                    beta = ratio;
                otherwise
                    beta = 0;
            end
            eta = {beta, 1; 1, 0};
            P = obj.computePenalty(side, eta);
        end

        function P = computeDirichletBoundaryFluxPenalty(obj, side, ratio)
            % COMPUTEDIRICHLETBOUNDARYFLUXPENALTY Compute penalty
            % parameters for Dirichlet boundaries.
            %
            %   P = computeDirichletBoundaryFluxPenalty(obj, side, ratio)
            %   calculates penalty coefficients for Dirichlet boundary flux
            %   terms based on the flow direction @a side and face scaling
            %   factors @a ratio. Returns penalty structure @a P for
            %   boundary stabilization in discontinuous Galerkin methods.

            T = obj.PenaltyType;

            switch T{1, 1}
                case 'boundary'
                    switch T{1, 2}
                        case 'central'
                            beta = 1 / 2;
                        case 'right'
                            beta = (side > 0);
                        case 'left'
                            beta = (side < 0);
                        otherwise
                            beta = 0;
                    end
                case 'boundaryw'
                    switch T{1, 2}
                        case 'central'
                            beta = ratio / 2;
                        case 'right'
                            beta = ratio .* (side > 0);
                        case 'left'
                            beta = ratio .* (side < 0);
                        otherwise
                            beta = 0;
                    end
                case 'all'
                    switch T{1, 2}
                        case 'central'
                            beta = 1 / 2;
                        case 'right'
                            beta = (side > 0);
                        case 'left'
                            beta = (side < 0);
                        otherwise
                            beta = 0;
                    end
                case 'allw'
                    switch T{1, 2}
                        case 'central'
                            beta = ratio / 2;
                        case 'right'
                            beta = ratio .* (side > 0);
                        case 'left'
                            beta = ratio .* (side < 0);
                        otherwise
                            beta = 0;
                    end
                otherwise
                    beta = 0;
            end
            eta = {beta, 0; 0, 0};
            P = obj.computePenalty(side, eta);
        end

        function P = computePenalty(obj, side, eta)
            % COMPUTEPENALTY Compute penalty coefficients from base
            % parameters.
            %
            %   P = computePenalty(obj, side, eta) transforms base penalty
            %   parameters @a eta and flow direction @a side into the final
            %   penalty coefficients @a P used in the assembly process. The
            %   penalty formulation depends on the configured penalty type.

            T = obj.PenaltyType;
            P = cell(2, 2);

            switch T{1, 2}
                case 'right'
                    beta = 1 / 2;
                case 'left'
                    beta = -1 / 2;
                otherwise
                    beta = 0;
            end

            P{1, 2} = side .* eta{1, 2} .* beta;

            switch T{1, 1}
                case {'boundary', 'all', 'boundaryw', 'allw'}
                    alpha = 1;
                otherwise
                    alpha = 0;
            end

            P{1, 1} = side .* eta{1, 1} .* alpha;

            switch T{2, 1}
                case 'right'
                    beta = 1 / 2;
                case 'left'
                    beta = -1 / 2;
                otherwise
                    beta = 0;
            end

            P{2, 1} = side .* eta{2, 1} .* beta;
        end

        function G = assemblePointwiseVolumeMatrix(obj, field, varargin)
            % Keep local contractions bounded and coalesce one sparse page
            % group per block, instead of adding a global sparse per cell.
            nd = obj.Space.NDims;
            ne = obj.Space.NMeshElements;
            nl = obj.Space.NLocalDofs;
            quadrature = obj.Space.Element.Volume;
            values = quadrature.Values;
            partials = conj(quadrature.Partials{1});
            weights = quadrature.Weights;
            inverse = obj.Space.Mesh.computeElementInverseJacobians();
            if size(inverse,3)==1, inverse=repmat(inverse,1,1,ne); end
            G = obj.assembleConstantVolumeMatrix(eye(nd));
            for direction = 1:nd, G{2,1}{direction}=sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs); end
            chunkSize = max(1,floor(2^19/max(1,nl^2+nd^2*quadrature.NPoints)));
            for first = 1:chunkSize:ne
                elements = first:min(first+chunkSize-1,ne);
                tensor = obj.samplePointwiseTensor(field,quadrature.Nodes,elements,varargin{:});
                for direction = 1:nd
                    local = zeros(nl,nl,numel(elements));
                    for page = 1:numel(elements)
                        element = elements(page);
                        for axis = 1:nd
                            coefficient = reshape(tensor(direction,axis,:,page),1,[]);
                            for referenceAxis = 1:nd
                                local(:,:,page) = local(:,:,page)+inverse(referenceAxis,axis,element) ...
                                    *(partials(:,:,referenceAxis).*(weights.*coefficient))*values.';
                            end
                        end
                    end
                    local = obj.Space.Element.solveMoments(local);
                    G{2,1}{direction}=G{2,1}{direction}+mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,local,testElements=elements,trialElements=elements));
                end
            end
        end

        function G = assemblePointwiseFluxMatrix(obj, field, varargin)
            % ASSEMBLEPOINTWISEFLUXMATRIX Assemble flux contribution to
            % adjoint matrix.

            nd = obj.Space.NDims;
            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs)}, 1, nd)}, 2, 2);

            EII = obj.Space.Mesh.getInternalElements();
            for LFI = 1:obj.Space.Element.NFluxes
                % Empty element selections otherwise mean all elements in
                % mesh/assembly helpers; an empty interior must add nothing.
                if isempty(EII), break; end
                GF = obj.assemblePointwiseInternalFluxMatrix(field, EII, LFI, varargin{:});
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
                    GF = obj.assemblePointwiseInternalFluxMatrix(field, EI, LFI, varargin{:});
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
                            GF = obj.assemblePointwiseInternalFluxMatrix(field, EI, LFI, varargin{:});
                        case 'dirichlet'
                            GF = obj.assemblePointwiseFaceMatrix(field, EI, LFI, true, varargin{:});
                    end
                    for d = 1:nd
                        G{1, 2}{d} = G{1, 2}{d} + GF{1, 2}{d};
                        G{2, 1}{d} = G{2, 1}{d} + GF{2, 1}{d};
                        G{1, 1}{d} = G{1, 1}{d} + GF{1, 1}{d};
                    end
                end
            end
        end

        function G = assemblePointwiseInternalFluxMatrix(obj, field, EI, LFI, varargin)
            G = obj.assemblePointwiseFaceMatrix(field, EI, LFI, false, varargin{:});
        end

        function G = assemblePointwiseFaceMatrix(obj, field, EI, LFI, boundary, varargin)
            nd = obj.Space.NDims;
            nl = obj.Space.NLocalDofs;
            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs)},1,nd)},2,2);
            quadrature = obj.Space.Element.Flux(LFI);
            values = quadrature.Values;
            normal = obj.Space.Mesh.computeOutwardNormals(EI,LFI);
            ratio = obj.Space.Mesh.computeFaceScalingFactors(EI,LFI);
            if size(normal,2)==1, normal=repmat(normal,1,numel(EI)); end
            if isscalar(ratio), ratio=repmat(ratio,numel(EI),1); end
            side = sign(sum(obj.FluxDirection.*normal,1));
            if boundary
                penalty = obj.computeDirichletBoundaryFluxPenalty(side,ratio(:).');
            else
                penalty = obj.computeInternalFluxPenalty(side,ratio(:).');
                padding='empty';
                if strcmp(obj.BcType,'periodic'), padding='wrap'; end
                [neighbors,neighborFaces] = obj.Space.Mesh.findNeighborElements(EI,LFI,padding);
                if isscalar(neighborFaces), neighborFaces=repmat(neighborFaces,numel(EI),1); end
            end
            chunkSize = max(1,floor(2^19/max(1,6*nl^2+2*nl*quadrature.NPoints)));
            for first = 1:chunkSize:numel(EI)
                selection = first:min(first+chunkSize-1,numel(EI));
                elements = EI(selection);
                tensor = obj.samplePointwiseTensor(field,quadrature.Nodes,elements,varargin{:});
                if ~boundary
                    [aligned,~,neighborPoints] = mdemat.common.fem.neighborTraceValues( ...
                        obj.Space,elements,LFI,neighbors(selection),neighborFaces(selection));
                    neighborTensor = obj.samplePhysicalTensor(field,neighborPoints, ...
                        quadrature.NPoints,numel(elements),varargin{:});
                end
                for direction = 1:nd
                    local12=zeros(nl,nl,numel(selection));local21=local12;
                    external12=local12;external21=local12;
                    for page = 1:numel(selection)
                        index = selection(page);
                        coefficient12=ratio(index)*normal(direction,index);
                        coefficient21=zeros(1,quadrature.NPoints);
                        for axis = 1:nd
                            coefficient21=coefficient21+ratio(index)*normal(axis,index) ...
                                *reshape(tensor(direction,axis,:,page),1,[]);
                        end
                        test12=conj(values).*(quadrature.Weights*coefficient12);
                        test21=conj(values).*(quadrature.Weights.*coefficient21);
                        local12(:,:,page)=test12*values.';
                        local21(:,:,page)=test21*values.';
                        if ~boundary
                            external12(:,:,page)=test12*aligned(:,:,page).';
                            % G21 is div(D*u): the exterior trial carries
                            % its own coefficient trace, including translated
                            % periodic partners. G12 remains unweighted.
                            exteriorCoefficient=zeros(1,quadrature.NPoints);
                            for axis = 1:nd
                                exteriorCoefficient=exteriorCoefficient+ratio(index)*normal(axis,index) ...
                                    *reshape(neighborTensor(direction,axis,:,page),1,[]);
                            end
                            exteriorTest=conj(values).*(quadrature.Weights.*exteriorCoefficient);
                            external21(:,:,page)=exteriorTest*aligned(:,:,page).';
                        end
                    end
                    local12=obj.Space.Element.solveMoments(local12);
                    local21=obj.Space.Element.solveMoments(local21);
                    p11=reshape(penalty{1,1}(selection).*side(selection).*normal(direction,selection),1,1,[]);
                    if boundary
                        G{1,2}{direction}=G{1,2}{direction}+mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,local12,testElements=elements));
                        G{1,1}{direction}=G{1,1}{direction}-mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,local21.*p11,testElements=elements));
                    else
                        p12=reshape(penalty{1,2}(selection),1,1,[]);
                        p21=reshape(penalty{2,1}(selection),1,1,[]);
                        G{1,2}{direction}=G{1,2}{direction}+mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,local12.*(0.5-p12),testElements=elements));
                        G{2,1}{direction}=G{2,1}{direction}+mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,local21.*(0.5-p21),testElements=elements));
                        G{1,1}{direction}=G{1,1}{direction}-mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,local12.*p11,testElements=elements));
                        external12=obj.Space.Element.solveMoments(external12);
                        external21=obj.Space.Element.solveMoments(external21);
                        G{1,2}{direction}=G{1,2}{direction}+mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space, ...
                            external12.*(0.5+p12),testElements=elements,trialElements=neighbors(selection)));
                        G{2,1}{direction}=G{2,1}{direction}+mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space, ...
                            external21.*(0.5+p21),testElements=elements,trialElements=neighbors(selection)));
                        G{1,1}{direction}=G{1,1}{direction}+mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space, ...
                            external12.*p11,testElements=elements,trialElements=neighbors(selection)));
                    end
                end
            end
        end

        function tensor = samplePointwiseTensor(obj, field, nodes, EI, varargin)
            points = obj.Space.Mesh.collocate(nodes,EI);
            tensor = obj.samplePhysicalTensor(field,points,size(nodes,2),numel(EI),varargin{:});
        end

        function tensor = samplePhysicalTensor(obj, field, points, pointCount, elementCount, varargin)
            nd = obj.Space.NDims;
            sampled = field(points,varargin{:});
            count = size(points,2);
            if ~isnumeric(sampled) || any(~isfinite(sampled),'all')
                error('mdemat:fem:InvalidTensorField','Tensor samples must be finite numeric values.');
            end
            % Tensor pages are bounded by the assembly's local group.
            sampled = full(sampled);
            if nd>1 && isequal(size(sampled),[nd,nd])
                tensor = repmat(sampled,1,1,pointCount,elementCount);
                return;
            end
            if isscalar(sampled)
                sampled = repmat(sampled,1,count);
            elseif size(sampled,2)~=count && size(sampled,1)==count
                sampled = sampled.';
            end
            if isequal(size(sampled),[1,count])
                tensor = reshape(eye(nd),nd*nd,1).*sampled;
            elseif isequal(size(sampled),[nd*nd,count])
                tensor = sampled;
            else
                error('mdemat:fem:InvalidTensorField', ...
                    'Tensor samples require scalar or d^2 components by physical points.');
            end
            tensor = reshape(tensor,nd,nd,pointCount,elementCount);
        end

        function G = assemblePointwiseFluxVector(obj, field, func, mode, varargin)
            nd = obj.Space.NDims;
            nf = obj.Space.Element.NFluxes;
            if strcmp(mode, 'face_full'), count = nf; else, count = nd; end
            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,1)}, 1, count)}, 2, 2);
            for face = 1:nf
                selected = obj.Space.Mesh.getBoundaryElements(face);
                if isempty(selected), continue; end
                quadrature = obj.Space.Element.Flux(face);
                values = quadrature.Values;
                tensor = obj.samplePointwiseTensor(field, quadrature.Nodes, selected, varargin{:});
                normal = obj.Space.Mesh.computeOutwardNormals(selected, face);
                ratio = obj.Space.Mesh.computeFaceScalingFactors(selected, face);
                if size(normal, 2) == 1, normal = repmat(normal, 1, numel(selected)); end
                if isscalar(ratio), ratio = repmat(ratio, numel(selected), 1); end
                side = sign(sum(obj.FluxDirection.*normal, 1));
                penalty = obj.computeDirichletBoundaryFluxPenalty(side, ratio(:).');
                faceParts = repmat({repmat({sparse(obj.Space.NGlobalDofs,1)}, 1, nd)}, 2, 2);
                for element = 1:numel(selected)
                    if ismember(mode, {'face', 'face_full'})
                        args = [{face}, varargin];
                    else
                        args = varargin;
                    end
                    trace = obj.Space.feval(func, quadrature.Nodes, EI=selected(element), args=args);
                    for d = 1:nd
                        coefficient = zeros(1, quadrature.NPoints);
                        for k = 1:nd
                            coefficient = coefficient+ratio(element)*normal(k, element) ...
                                *reshape(tensor(d, k, :, element), 1, []);
                        end
                        local = obj.Space.Element.solveMoments( ...
                            (conj(values).*(quadrature.Weights.*coefficient))*trace);
                        vector = mdemat.common.fem.scatterVector(obj.Space,mdemat.common.fem.localLoadBlock(obj.Space,local, testElements=selected(element)));
                        faceParts{2, 1}{d} = faceParts{2, 1}{d}+vector;
                        faceParts{1, 1}{d} = faceParts{1, 1}{d}+(penalty{1, 1}(element)*side(element)*normal(d,element))*vector;
                    end
                end
                if strcmp(mode, 'face_full')
                    G{1, 1}{face} = faceParts{1, 1};
                    G{2, 1}{face} = faceParts{2, 1};
                else
                    for d = 1:nd
                        G{1, 1}{d} = G{1, 1}{d}+faceParts{1, 1}{d};
                        G{2, 1}{d} = G{2, 1}{d}+faceParts{2, 1}{d};
                    end
                end
            end
        end

        function G = assembleConstantVolumeMatrix(obj, field)
            % ASSEMBLEVOLUMEMATRIX Assemble volume contribution to elliptic
            % matrix.

            %< Sizes
            nd = obj.Space.NDims;

            %< Inverse of Jacobian
            invJ = obj.Space.Mesh.computeElementInverseJacobians(); % (nd, nd, ne)

            %< Integration data
            W = obj.Space.Element.Volume.Weights; % (1, nq)
            V = conj(obj.Space.Element.Volume.Partials{1}); % (nl, nq, nd)
            U = obj.Space.Element.Volume.Values; % (nl, nq)

            %< Reference matrices
            R = pagemtimes(V.*W, U.'); % (nl, nl, nd)
            R = obj.Space.Element.solveMoments(R); % (nl, nl, nd)

            %< Initialization
            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs)}, 1, nd)}, 2, 2);

            %< Physical matrices for (1, 2) component
            L = reshape(R, [], nd) * reshape(invJ, nd, []); % (nl^2, nd, ne)
            L = reshape(L, size(V, 1), size(U, 1), nd, []); % (nl, nl, nd, ne)

            for d = 1:nd
                Ld = reshape(L(:, :, d, :), obj.Space.NLocalDofs, obj.Space.NLocalDofs, []);
                G{1, 2}{d} = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,Ld));
            end

            %< Physical matrices for (2, 1) component
            field = permute(field, [2, 1, 3]);
            C = reshape(pagemtimes(invJ, field), nd, nd, []); % (nd, nd, ne)
            L = reshape(R, [], nd) * reshape(C, nd, []); % (nl^2, nd, ne)
            L = reshape(L, size(V, 1), size(U, 1), nd, []); % (nl, nl, nd, ne)

            for d = 1:nd
                Ld = reshape(L(:, :, d, :), obj.Space.NLocalDofs, obj.Space.NLocalDofs, []);
                G{2, 1}{d} = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,Ld));
            end
        end

        function G = assembleConstantFluxMatrix(obj, field)
            % ASSEMBLEFLUXMATRIX Assemble flux contribution to elliptic
            % matrix.

            % Initialization
            nd = obj.Space.NDims;
            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs)}, 1, nd)}, 2, 2);

            %< Add contribution from internal elements
            EII = obj.Space.Mesh.getInternalElements(); % (:, 1)
            for LFI = 1:obj.Space.Element.NFluxes
                if isempty(EII), break; end
                GF = obj.assembleConstantInternalFluxMatrix(field, EII, LFI);
                for d = 1:nd
                    G{1, 2}{d} = G{1, 2}{d} + GF{1, 2}{d};
                    G{2, 1}{d} = G{2, 1}{d} + GF{2, 1}{d};
                    G{1, 1}{d} = G{1, 1}{d} + GF{1, 1}{d};
                end
            end

            %< Add contribution from boundary elements
            EIB = obj.Space.Mesh.getBoundaryElements(); % (:, 1)
            for LFI = 1:obj.Space.Element.NFluxes
                %< Find elements of which LFI-th face is not on boundary
                EI = obj.Space.Mesh.findInternalElements(EIB, LFI);
                if ~isempty(EI)
                    GF = obj.assembleConstantInternalFluxMatrix(field, EI, LFI);
                    for d = 1:nd
                        G{1, 2}{d} = G{1, 2}{d} + GF{1, 2}{d};
                        G{2, 1}{d} = G{2, 1}{d} + GF{2, 1}{d};
                        G{1, 1}{d} = G{1, 1}{d} + GF{1, 1}{d};
                    end
                end

                %< Find elements of which LFI-th face is on boundary
                EI = obj.Space.Mesh.findBoundaryElements(EIB, LFI);
                if ~isempty(EI)
                    switch obj.BcType
                        case 'periodic'
                            GF = obj.assembleConstantInternalFluxMatrix(field, EI, LFI);
                        case 'dirichlet'
                            GF = obj.assembleConstantBoundaryFluxMatrix(field, EI, LFI);
                    end
                    for d = 1:nd
                        G{1, 2}{d} = G{1, 2}{d} + GF{1, 2}{d};
                        G{2, 1}{d} = G{2, 1}{d} + GF{2, 1}{d};
                        G{1, 1}{d} = G{1, 1}{d} + GF{1, 1}{d};
                    end
                end
            end
        end

        function G = assembleConstantInternalFluxMatrix(obj, field, EI, LFI)
            % ASSEMBLEINTERNALFLUXMATRIX Assemble internal flux
            % contributions.

            %< Sizes
            nd = obj.Space.NDims;
            nl = obj.Space.NLocalDofs;

            %< Outward normal vectors
            normal = obj.Space.Mesh.computeOutwardNormals(EI, LFI); % (nd, :)

            %< Face scaling factors
            ratio = obj.Space.Mesh.computeFaceScalingFactors(EI, LFI); % (:, 1)
            ratio = reshape(ratio, 1, []);

            %< Determine side
            direction = obj.FluxDirection; % (nd, 1)
            side = sign(sum(direction.*normal, 1)); % (1, :)

            %< Penalty parameters
            P = obj.computeInternalFluxPenalty(side, ratio);

            %< Face coefficients
            fullField=field;
            field = mdemat.custom.dg.cellCoefficientPages(field,[nd,nd],obj.Space.NMeshElements,EI);
            FC1 = ratio .* normal; % (nd, :)
            normal = reshape(normal, nd, 1, []); % (nd, 1, :)
            FC2 = ratio .* reshape(pagemtimes(field, normal), nd, []);

            %< Test basis values and weights
            V = conj(obj.Space.Element.Flux(LFI).Values); % (nl, nq)
            W = obj.Space.Element.Flux(LFI).Weights; % (1, nq)

            %< Initialization
            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs)}, 1, nd)}, 2, 2);

            %< Interior contribution
            U = obj.Space.Element.Flux(LFI).Values; % (nl, nq)
            L = (V.*W) * U.'; % nl x nl
            L = obj.Space.Element.solveMoments(L); % (nl, nl)
            L = reshape(L, nl, nl, 1);
            for d = 1:nd
                %< (1, 2) component
                C = reshape(FC1(d, :), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=EI, trialElements=EI));
                G{1, 2}{d} = G{1, 2}{d} + A / 2;
                C = reshape(FC1(d, :).*P{1, 2}, 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=EI, trialElements=EI));
                G{1, 2}{d} = G{1, 2}{d} - A;
                %< (2, 1) component
                C = reshape(FC2(d, :), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=EI, trialElements=EI));
                G{2, 1}{d} = G{2, 1}{d} + A / 2;
                C = reshape(FC2(d, :).*P{2, 1}, 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=EI, trialElements=EI));
                G{2, 1}{d} = G{2, 1}{d} - A;
                %< (1, 1) component
                C = reshape(FC1(d, :).*P{1, 1}.*side.*normal(d, :), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=EI, trialElements=EI));
                G{1, 1}{d} = G{1, 1}{d} - A;
            end

            %< Exterior contribution
            padding='empty';
            if strcmp(obj.BcType,'periodic'), padding='wrap'; end
            [NEI, NLFI] = obj.Space.Mesh.findNeighborElements(EI, LFI, padding); % (ne, 1)
            U = mdemat.common.fem.neighborTraceValues(obj.Space, EI, LFI, NEI, NLFI);
            if obj.DifferentialForm=="conservative"
                neighborField=mdemat.custom.dg.cellCoefficientPages(fullField,[nd,nd],obj.Space.NMeshElements,NEI);
                exteriorFC2=ratio.*reshape(pagemtimes(neighborField,normal),nd,[]);
            else
                exteriorFC2=FC2;
            end
            L = pagemtimes(V.*W, pagetranspose(U)); % (nl, nl, ne)
            L = obj.Space.Element.solveMoments(L); % (nl, nl, ne)
            for d = 1:nd
                %< (1, 2) component
                C = reshape(FC1(d, :), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=EI, trialElements=NEI));
                G{1, 2}{d} = G{1, 2}{d} + A / 2;
                C = reshape(FC1(d, :).*P{1, 2}, 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=EI, trialElements=NEI));
                G{1, 2}{d} = G{1, 2}{d} + A;
                %< (2, 1) component
                C = reshape(exteriorFC2(d, :), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=EI, trialElements=NEI));
                G{2, 1}{d} = G{2, 1}{d} + A / 2;
                C = reshape(exteriorFC2(d, :).*P{2, 1}, 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=EI, trialElements=NEI));
                G{2, 1}{d} = G{2, 1}{d} + A;
                %< (1, 1) component
                C = reshape(FC1(d, :).*P{1, 1}.*side.*normal(d, :), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=EI, trialElements=NEI));
                G{1, 1}{d} = G{1, 1}{d} + A;
            end
        end

        function G = assembleConstantBoundaryFluxMatrix(obj, field, EI, LFI)
            % ASSEMBLEBOUNDARYFLUXMATRIX Assemble boundary flux matrix.

            %< Sizes
            nd = obj.Space.NDims;
            nl = obj.Space.NLocalDofs;

            %< Outward normal vectors
            normal = obj.Space.Mesh.computeOutwardNormals(EI, LFI); % (nd, :)

            %< Face scaling factors
            ratio = obj.Space.Mesh.computeFaceScalingFactors(EI, LFI); % (:, 1)
            ratio = reshape(ratio, 1, []);

            %< Determine side
            direction = obj.FluxDirection; % (nd, 1)
            side = sign(sum(direction.*normal, 1)); % (1, :)

            %< Penalty parameters
            P = obj.computeDirichletBoundaryFluxPenalty(side, ratio);

            %< Face coefficients
            field = mdemat.custom.dg.cellCoefficientPages(field,[nd,nd],obj.Space.NMeshElements,EI);
            FC1 = ratio .* normal; % (nd, :)
            normal = reshape(normal, nd, 1, []); % (nd, 1, :)
            FC2 = ratio .* reshape(pagemtimes(field, normal), nd, []);

            %< Test basis values and weights
            V = conj(obj.Space.Element.Flux(LFI).Values); % (nl, nq)
            W = obj.Space.Element.Flux(LFI).Weights; % (1, nq)

            %< Initialization
            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs)}, 1, nd)}, 2, 2);

            %< Interior contribution
            U = obj.Space.Element.Flux(LFI).Values; % (nl, nq)
            L = (V.*W) * U.'; % (nl, nl)
            L = obj.Space.Element.solveMoments(L); % (nl, nl)
            L = reshape(L, nl, nl, 1);
            for d = 1:nd
                %< (1, 2) component
                C = reshape(FC1(d, :), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=EI, trialElements=EI)); % average
                G{1, 2}{d} = G{1, 2}{d} + A;
                %< (1, 1) component
                C = reshape(FC2(d, :).*P{1, 1}.*side.*normal(d, :), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=EI, trialElements=EI)); % jump
                G{1, 1}{d} = G{1, 1}{d} - A;
            end
        end

        function G = assembleConstantFluxVector(obj, field, func, mode, varargin)
            % ASSEMBLEFLUXVECTOR Assemble flux contribution to elliptic vector.

            % Initialization
            nd = obj.Space.NDims;
            nf = obj.Space.Element.NFluxes;
            if strcmpi(mode, 'face_full')
                G = repmat({repmat({sparse(obj.Space.NGlobalDofs,1)}, 1, nf)}, 2, 2);    
            else
                G = repmat({repmat({sparse(obj.Space.NGlobalDofs,1)}, 1, nd)}, 2, 2);
            end

            % Contribution from boundary elements
            EIB = obj.Space.Mesh.getBoundaryElements(); % (:, 1)
            for LFI = 1:nf
                % Find elements of which LFI-th face is on boundary
                EI = obj.Space.Mesh.findBoundaryElements(EIB, LFI);
                if ~isempty(EI)
                    GF = obj.assembleConstantBoundaryFluxVector(field, func, EI, LFI, mode, varargin{:});
                    if strcmpi(mode, 'face_full')
                        G{1, 1}{LFI} = GF{1, 1};
                        G{2, 1}{LFI} = GF{2, 1};
                    else
                        for d = 1:nd
                            G{1, 1}{d} = G{1, 1}{d} + GF{1, 1}{d};
                            G{2, 1}{d} = G{2, 1}{d} + GF{2, 1}{d};
                        end
                    end
                end
            end
        end

        function G = assembleConstantBoundaryFluxVector(obj, field, func, EI, LFI, mode, varargin)
            % ASSEMBLEBOUNDARYFLUXVECTOR Assemble boundary flux vector.

            % Sizes
            nd = obj.Space.NDims;
            nl = obj.Space.NLocalDofs;
            ne = length(EI);

            % Outward normal vectors
            normal = obj.Space.Mesh.computeOutwardNormals(EI, LFI); % (nd, :)

            % Face scaling factors
            ratio = obj.Space.Mesh.computeFaceScalingFactors(EI, LFI); % (:, 1)
            ratio = reshape(ratio, 1, []); % (1, :)

            % Determine side
            direction = obj.FluxDirection; % (nd, 1)
            side = sign(sum(direction.*normal, 1)); % (1, :)

            % Penalty parameters
            P = obj.computeDirichletBoundaryFluxPenalty(side, ratio);

            % Face coefficients
            field = mdemat.custom.dg.cellCoefficientPages(field,[nd,nd],obj.Space.NMeshElements,EI);
            normal = reshape(normal, nd, 1, []); % (nd, 1, :)
            FC2 = ratio .* reshape(pagemtimes(field, normal), nd, []);

            % Read-only native arrays avoid cloning every face Integrator
            % four times. Derived Element getters retain their original path.
            nativeElement = ismember(class(obj.Space.Element), { ...
                'mdemat.common.fem.Element', ...
                'mdemat.common.fem.element.ExpansionElement', ...
                'mdemat.common.fem.element.ModalExpansionElement', ...
                'mdemat.common.fem.element.NodalExpansionElement'});
            if nativeElement
                quadrature = obj.Space.Element.fluxData(LFI);
                V = conj(quadrature.Values); W = quadrature.Weights;
                nq = quadrature.NPoints; xRef = quadrature.Nodes;
            else
                V = conj(obj.Space.Element.Flux(LFI).Values); % (nl, nq)
                W = obj.Space.Element.Flux(LFI).Weights; % (1, nq)
                nq = obj.Space.Element.Flux(LFI).NPoints;
                xRef = obj.Space.Element.Flux(LFI).Nodes; % (nd, nq)
            end
            switch mode
                case ''
                    U = obj.Space.feval(func, xRef, EI=EI, args = varargin); % (nq*ne, nc)
                case {'face', 'face_full'}
                    U = obj.Space.feval(func, xRef, EI=EI, args = [LFI, varargin]); % (nq*ne, nc)
            end
            U = reshape(U, nq, []); % (nq, ne*nc)

            G = repmat({repmat({sparse(obj.Space.NGlobalDofs,1)}, 1, nd)}, 2, 2);
            % Native mass recovery is independent of the output direction.
            % Reuse only this call's result; an actual Element subclass may
            % specialize solveMoments and must retain each directional stage.
            reuseMoments = nativeElement;
            if reuseMoments
                L = obj.Space.Element.solveMoments((V.*W)*U);
                L = reshape(L, nl, ne, []);
            end
            for d = 1:nd
                if ~reuseMoments
                    L = obj.Space.Element.solveMoments((V.*W)*U);
                    L = reshape(L, nl, ne, []);
                end
                C = reshape(FC2(d, :), 1, []); % (1, ne)
                G{2, 1}{d} = mdemat.common.fem.scatterVector(obj.Space,mdemat.common.fem.localLoadBlock(obj.Space,L.*C, testElements=EI));
                C = reshape(FC2(d, :).*P{1, 1}.*side.*normal(d, :), 1, []); % (1, ne)
                G{1, 1}{d} = mdemat.common.fem.scatterVector(obj.Space,mdemat.common.fem.localLoadBlock(obj.Space,L.*C, testElements=EI));
            end
        end
    end
    methods (Access=private)
        function endAssembly(obj),obj.Running=false;end
    end

end
