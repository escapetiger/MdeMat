classdef UpwindAssembly < handle
    % FINITEELEMENTUPWINDASSEMBLY Assembly for finite element upwind
    % operators.
    %
    %   UpwindAssembly handles the assembly of upwind finite
    %   element operators. These operators are mainly used for describing
    %   advection procedure.
    
    properties (SetAccess = private)
        Space
    end

    properties (SetAccess = private)
        BcType % Boundary condition type
    end
    
    properties (Access=private)
        Running = false
    end

    methods
        function obj = UpwindAssembly(space, bcType)
            % FINITEELEMENTUPWINDASSEMBLY Constructor for upwind assembly.
            %
            %   obj = UpwindAssembly(space, bcType) creates an
            %   upwind assembly object with specified finite element @a
            %   space and boundary condition @a bcType. The upwind method
            %   provides stable discretization of advection operators by
            %   biasing the flux calculation based on flow direction.
            
            arguments
                space mdemat.common.fem.Space
                bcType{mustBeMember(bcType, {'periodic', 'dirichlet', 'reflecting'})}
            end
            
            obj.Space = space;
            obj.BcType=bcType;
            if strcmp(bcType,'reflecting'),obj.validateReflectingSpace();end
        end
        
        function obj = setBcType(obj, bcType)
            % SETBCTYPE Set boundary condition type for upwind assembly.
            %
            %   obj = setBcType(obj, bcType) validates and sets the
            %   boundary condition type to @a bcType. Upwind methods handle
            %   boundary conditions by considering the flow direction at
            %   boundaries to determine whether inflow or outflow
            %   conditions apply.
            
            arguments
                obj mdemat.custom.dg.UpwindAssembly
                bcType{mustBeMember(bcType, {'periodic', 'dirichlet', 'reflecting'})}
            end
            
            obj.assertIdle();
            if strcmp(bcType,'reflecting'),obj.validateReflectingSpace();end
            obj.BcType = bcType;
        end
        
        function G = assembleMatrix(obj, field, bias)
            % ASSEMBLEMATRIX Assemble upwind advection matrix.
            %
            %   G = assembleMatrix(obj, field) assembles the global matrix
            %   for the upwind discretization of the advection operator \f$
            %   \nabla \cdot (a u) \f$ where @a advection represents the
            %   advection velocity \f$ a \f$.
            %
            %   G = assembleMatrix(obj, field, bias) uses @a bias for
            %   upwind bias calculation, otherwise uses @a field.
            
            arguments
                obj mdemat.custom.dg.UpwindAssembly
                field{mustBeNumeric}
                bias{mustBeNumeric} = []
            end
            guard=obj.beginAssembly(); %#ok<NASGU>
            if strcmp(obj.BcType,'reflecting')
                obj.validateReflectingSpace();
                mdemat.common.geometry.reflectionPartners(field);
                if size(field,1)~=obj.Space.NDims
                    error('mdemat:dg:ReflectionVelocityShape','Provide dimension-by-velocity Cartesian columns.');
                end
                if ~isempty(bias)&&~isequal(double(bias),double(field))
                    error('mdemat:dg:ReflectionBias','Reflecting transport uses each physical velocity as its own upwind bias.');
                end
                G=obj.assembleReflectingMatrix(full(double(field)));
                validateMatrix(G,obj.Space.NGlobalDofs*size(field,2));
                return
            end
            if ~isempty(obj.Space.Element.Recipe)
                G=obj.assembleRecipeMatrix(field,bias);
                validateMatrix(G,obj.Space.NGlobalDofs);return
            end
            nd = obj.Space.NDims;
            
            field = mdemat.custom.dg.cellCoefficientPages(field,nd,obj.Space.NMeshElements);
            
            if isempty(bias)
                bias = field;
            else
                bias = mdemat.custom.dg.cellCoefficientPages(bias,nd,obj.Space.NMeshElements);
            end
            
            GV = obj.assembleVolumeMatrix(field);
            GF = obj.assembleFluxMatrix(field, bias);
            G = GF - GV;
            validateMatrix(G,obj.Space.NGlobalDofs);
        end
        
        function G = assembleVector(obj, field, bias, func, options)
            % ASSEMBLEVECTOR Assemble the vector contribution for
            % the divergence of piecewise constant advection field.
            %
            %   G = assembleVector(obj, field, bias, func) assembles the
            %   vector contribution for the upwind operator with advection
            %   @a field, upwind @a bias, and boundary function @a func.
            %
            %   G = assembleVector(obj, field, bias, func, options) allows
            %   additional arguments to be passed to function evaluation
            %   through @a options.args.
            
            arguments
                obj mdemat.custom.dg.UpwindAssembly
                field{mustBeNumeric}
                bias{mustBeNumeric} = []
                func{mustBeBoundaryFunctionOrEmpty} = []
                options.mode = ''
                options.args cell = {}
            end
            guard=obj.beginAssembly(); %#ok<NASGU>
            if strcmp(obj.BcType,'reflecting')
                obj.validateReflectingSpace();
                mdemat.common.geometry.reflectionPartners(field);
                if size(field,1)~=obj.Space.NDims
                    error('mdemat:dg:ReflectionVelocityShape','Provide dimension-by-velocity Cartesian columns.');
                end
                if ~isempty(bias)&&~isequal(double(bias),double(field))
                    error('mdemat:dg:ReflectionBias','Reflecting transport uses each physical velocity as its own upwind bias.');
                end
                if ~isempty(func)
                    error('mdemat:dg:ReflectionBoundaryData','Specular walls couple outgoing fields and have no prescribed boundary load.');
                end
                G=sparse(obj.Space.NGlobalDofs*size(field,2),1);return
            end
            if isempty(func)
                error('mdemat:dg:BoundaryFunction','Prescribed boundary assembly requires a function handle.');
            end
            if ~isempty(obj.Space.Element.Recipe)
                G=obj.assembleRecipeVector(field,bias,func,options.mode,options.args);return
            end
            if strcmpi(obj.BcType, 'periodic')
                G = sparse(obj.Space.NGlobalDofs,1);
                return;
            end
            
            nd = obj.Space.NDims;
            
            field = mdemat.custom.dg.cellCoefficientPages(field,nd,obj.Space.NMeshElements);
            
            if isempty(bias)
                bias = field;
            else
                bias = mdemat.custom.dg.cellCoefficientPages(bias,nd,obj.Space.NMeshElements);
            end
            
            G = obj.assembleFluxVector(field, bias, func, options.mode, options.args{:});
        end
    end
    
    methods (Access = protected)
        function guard=beginAssembly(obj)
            obj.assertIdle();obj.Running=true;
            guard=onCleanup(@()obj.endAssembly());
        end
        function assertIdle(obj)
            if obj.Running,error('mdemat:dg:AssemblyRunning','An active assembly cannot be reconfigured or reentered.');end
        end

        function G=assembleReflectingMatrix(obj,velocities)
            % The diagonal stages are the retained homogeneous-inflow DG
            % operators. Wall inflow is supplied by the reflected field in
            % the same physical cell, rather than by an external callback.
            nv=size(velocities,2);parts=cell(1,nv);
            for branch=1:nv
                field=velocities(:,branch);
                if ~isempty(obj.Space.Element.Recipe)
                    parts{branch}=obj.assembleRecipeMatrix(field,[]);
                else
                    pages=mdemat.custom.dg.cellCoefficientPages(field,obj.Space.NDims,obj.Space.NMeshElements);
                    parts{branch}=obj.assembleFluxMatrix(pages,pages)-obj.assembleVolumeMatrix(pages);
                end
                validateMatrix(parts{branch},obj.Space.NGlobalDofs);
            end
            partners=mdemat.common.geometry.reflectionPartners(velocities);
            G=blkdiag(parts{:})+obj.assembleReflectingBoundary(velocities,partners);
        end
        function G=assembleReflectingBoundary(obj,velocities,partners)
            % Actual physical wall trace stage, available to derived methods.
            G=reflectingBoundaryMatrix(obj.Space,velocities,partners);
        end
        function G=assembleRecipeMatrix(obj,field,bias)
            G=mdemat.custom.dg.recipeUpwind(obj.Space,obj.BcType,field,bias);
        end
        function G=assembleRecipeVector(obj,field,bias,func,mode,args)
            G=mdemat.custom.dg.recipeUpwind(obj.Space,obj.BcType,field,bias,func=func,mode=mode,args=args);
        end
        function G = assembleVolumeMatrix(obj, field)
            % ASSEMBLEVOLUMEMATRIX Assemble the matrix contribution from
            % volume integrals for the divergence of piecewise constant
            % advection advection.
            
            %< Sizes
            nd = obj.Space.NDims;
            
            %< Inverse of Jacobian
            invJ = obj.Space.Mesh.computeElementInverseJacobians(); % (nd, nd, ne)
            
            %< Integration data
            W = obj.Space.Element.Volume.Weights; % (1, nq)
            V = conj(obj.Space.Element.Volume.Partials{1}); % (nl, nq, nd)
            U = obj.Space.Element.Volume.Values; % (nl, nq)
            
            %< Reference matrices
            L = pagemtimes(V.*W, U.'); % (nl, nl, nd)
            L = obj.Space.Element.solveMoments(L); % (nl, nl, nd)
            
            %< Physical marices
            L = reshape(L, [], nd) * reshape(invJ, nd, []); % (nl^2, nd, ne)
            L = reshape(L, size(V, 1), size(U, 1), nd, []);
            L = sum(L.*reshape(field, 1, 1, nd, []), 3);
            L = reshape(L, size(V, 1), size(U, 1), []);
            G = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L));
        end
        
        function G = assembleFluxMatrix(obj, field, bias)
            % ASSEMBLEFLUXMATRIX Assemble the matrix contribution from flux
            % integrals for the divergence of piecewise constant advection
            % advection.
            
            %< Initialization
            G = sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs);
            
            %< Add contribution from internal elements
            IEI = obj.Space.Mesh.getInternalElements(); % (:, 1)
            for LFI = 1:obj.Space.Element.NFluxes
                if isempty(IEI), break; end
                GF = obj.assembleInternalFluxMatrix(field, bias, IEI, LFI);
                G = G + GF;
            end
            
            %< Add contribution from boundary elements
            BEI = obj.Space.Mesh.getBoundaryElements(); % (:, 1)
            for LFI = 1:obj.Space.Element.NFluxes
                %< Find elements of which LFI-th face is not on boundary
                EI = obj.Space.Mesh.findInternalElements(BEI, LFI);
                if ~isempty(EI)
                    GF = obj.assembleInternalFluxMatrix(field, bias, EI, LFI);
                    G = G + GF;
                end
                
                %< Find elements of which LFI-th face is on boundary
                EI = obj.Space.Mesh.findBoundaryElements(BEI, LFI);
                if ~isempty(EI)
                    GF = obj.assembleInternalFluxMatrix(field, bias, EI, LFI);
                    G = G + GF;
                end
            end
        end
        
        function G = assembleInternalFluxMatrix(obj, field, bias, EI, LFI)
            % ASSEMBLEINTERNALFLUXMATRIX Assemble internal flux
            % contributions for upwind.
            
            % Sizes
            nl = obj.Space.NLocalDofs;
            
            %< Outward normal vectors
            normal = obj.Space.Mesh.computeOutwardNormals(EI, LFI); % (nd, :)
            
            %< Select global-cell pages before contraction with this EI order.
            field = mdemat.custom.dg.cellCoefficientPages(field,obj.Space.NDims,obj.Space.NMeshElements,EI);
            bias = mdemat.custom.dg.cellCoefficientPages(bias,obj.Space.NDims,obj.Space.NMeshElements,EI);
            %< Stabilizer
            eta = sum(bias.*normal, 1);
            mask = eta < 0;
            if size(bias, 2) == 1 && size(normal, 2) == 1
                mask = repmat(mask, 1, length(EI));
            end
            
            %< Test basis values and weights
            V = conj(obj.Space.Element.Flux(LFI).Values); % (nl, nq)
            W = obj.Space.Element.Flux(LFI).Weights; % (1, nq)
            
            %< Face scaling factors
            ratio = obj.Space.Mesh.computeFaceScalingFactors(EI, LFI); % (1, :)
            ratio = reshape(ratio, 1, []);
            
            %< Face coefficients
            c = ratio .* sum(field.*normal, 1);
            
            %< Initialization
            G = sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs);
            
            %< Interior contribution
            if ~any(~mask)
                A = sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs);
            else
                U = obj.Space.Element.Flux(LFI).Values; % (nl, nq)
                L = (V.*W) * U.'; % (nl, nl)
                L = obj.Space.Element.solveMoments(L); % (nl, nl)
                L = reshape(L, nl, nl, 1);
                C = reshape(c(~mask), 1, 1, []);
                A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=EI(~mask), trialElements=EI(~mask)));
            end
            G = G + A;
            
            %< Exterior contribution
            if ~any(mask)
                A = sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs);
            else
                padding='empty';
                if strcmp(obj.BcType,'periodic'), padding='wrap'; end
                [NEI, NLFI] = obj.Space.Mesh.findNeighborElements(EI(mask), LFI, padding); % (ne, 1), (ne, 1)
                valid = NEI > 0;
                if ~any(valid)
                    % Inflow from outside a Dirichlet domain is prescribed
                    % data. It belongs to assembleVector, not an unknown column.
                    A = sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs);
                else
                    selected = EI(mask);
                    coefficients = c(mask);
                    if ~isscalar(NLFI), NLFI = NLFI(valid); end
                    U = mdemat.common.fem.neighborTraceValues(obj.Space, ...
                        selected(valid), LFI, NEI(valid), NLFI);
                    L = pagemtimes(V.*W, pagetranspose(U)); % (nl, nl, ne)
                    L = obj.Space.Element.solveMoments(L); % (nl, nl, ne)
                    C = reshape(coefficients(valid), 1, 1, []);
                    A = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L.*C, testElements=selected(valid), trialElements=NEI(valid)));
                end
            end
            G = G + A;
        end
        
        function G = assembleFluxVector(obj, field, bias, func, mode, varargin)
            % ASSEMBLEFLUXVECTOR Assemble the vector contribution
            % from flux integrals for the divergence of piecewise constant
            % advection advection.
            
            % Initialization
            G = sparse(obj.Space.NGlobalDofs,1);
            
            % Contribution from boundary elements
            BEI = obj.Space.Mesh.getBoundaryElements(); % (:, 1)
            for LFI = 1:obj.Space.Element.NFluxes
                % Find elements of which LFI-th face is on boundary
                EI = obj.Space.Mesh.findBoundaryElements(BEI, LFI);
                if ~isempty(EI)
                    GF = obj.assembleBoundaryFluxVector(field, bias, func, EI, LFI, mode, varargin{:});
                    G = G + GF;
                end
            end
        end
        
        function G = assembleBoundaryFluxVector(obj, field, bias, func, EI, LFI, mode, varargin)
            % ASSEMBLEBOUNDARYFLUXVECTOR Assemble boundary flux vector.
            
            % Outward normal vectors
            normal = obj.Space.Mesh.computeOutwardNormals(EI, LFI); % (nd, :)
            
            % Select global-cell pages before contraction with this EI order.
            field = mdemat.custom.dg.cellCoefficientPages(field,obj.Space.NDims,obj.Space.NMeshElements,EI);
            bias = mdemat.custom.dg.cellCoefficientPages(bias,obj.Space.NDims,obj.Space.NMeshElements,EI);
            % Stabilizer
            eta = sum(bias.*normal, 1);
            mask = eta < 0;
            if size(bias, 2) == 1 && size(normal, 2) == 1
                mask = repmat(mask, 1, length(EI));
            end
            
            if ~any(mask)
                G = sparse(obj.Space.NGlobalDofs,1);
                return;
            end
            
            % Face scaling factors
            ratio = obj.Space.Mesh.computeFaceScalingFactors(EI, LFI);
            ratio = reshape(ratio, 1, []); % (1, :)
            
            % Face coefficients
            C = ratio .* sum(field.*normal, 1); % (1, :)
            C = reshape(C(mask), 1, []); % (1, ne)
            
            % Test basis values and weights
            V = conj(obj.Space.Element.Flux(LFI).Values); % (nl, nq)
            W = obj.Space.Element.Flux(LFI).Weights; % (1, nq)
            
            % Face integration points
            nq = obj.Space.Element.Flux(LFI).NPoints;
            xRef = obj.Space.Element.Flux(LFI).Nodes; % (nd, nq)
            switch mode
                case ''
                    U = obj.Space.feval(func, xRef, EI=EI(mask), args = varargin); % (nd, nq, ne)
                case 'face'
                    U = obj.Space.feval(func, xRef, EI=EI(mask), args = [LFI, varargin]); % (nd, nq, ne)
            end
            U = reshape(U, nq, []); % (nq, ne)
            
            nl = obj.Space.NLocalDofs;
            ne = nnz(mask);
            L = (V.*W) * U; % (nl, ne)
            L = reshape(L, nl, []); % (nl, ne)
            L = obj.Space.Element.solveMoments(L); % (nl, ne)
            L = reshape(L, nl, ne, []);
            L = L .* C; % (nl, ne)
            G = mdemat.common.fem.scatterVector(obj.Space,mdemat.common.fem.localLoadBlock(obj.Space,L, testElements=EI(mask)));
        end
    end
    methods (Access=private)
        function validateReflectingSpace(obj)
            space=obj.Space;
            if ~isa(space.Mesh,'mdemat.data.mesh.Grid')||space.NDims>3|| ...
                    space.Conformity~="L2"||space.Element.ValueShape~=1|| ...
                    ~isa(space.Element.Geometry,'mdemat.data.geometry.Orthotope')
                error('mdemat:dg:ReflectionSpace','Reflecting upwind transport requires a scalar L2 Grid space in one to three dimensions.');
            end
        end
        function endAssembly(obj),obj.Running=false;end
    end

end

function validateMatrix(value,count)
if ~isfloat(value)||~isequal(size(value),[count,count])||any(~isfinite(value),'all')
    error('mdemat:dg:InvalidCandidate','An assembled upwind matrix must retain finite declared coefficient axes.');
end
end
function mustBeBoundaryFunctionOrEmpty(value)
if ~isempty(value),mustBeA(value,'function_handle');end
end
