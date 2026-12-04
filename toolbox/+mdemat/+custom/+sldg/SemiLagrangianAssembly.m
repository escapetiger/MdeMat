classdef SemiLagrangianAssembly < handle
    % SEMILAGRANGIANASSEMBLY Conservative characteristic DG transfers.
    %
    %   SemiLagrangianAssembly implements assembly operations for
    %   semi-Lagrangian finite element discretizations of transport equations.
    %   The semi-Lagrangian method follows characteristic curves backward in time
    %   to solve advection-dominated problems with excellent stability properties.
    %
    %   The assembly process involves clipping volume elements based on the
    %   advection field and time step to handle characteristics that may exit
    %   the computational domain. Status flags track whether clipping has been
    %   performed for matrix and vector assembly operations.
    %
    %   Uniform tensor expansions retain their exact reference-cell fast
    %   path. Other Cartesian spaces use sorted-axis overlaps and exact
    %   tensor quadrature. Affine simplex spaces use convex-cell intersections.
    %
    %   Periodic polytope transport requires an explicitly paired box domain.
    %   Inflow transport supports convex domains and evaluates boundary data
    %   at the first characteristic/boundary intersection, including its time.
    %   Reflecting transport uses a mirror-closed d-by-nv velocity set on a
    %   Cartesian Grid. Its joint transfer acts on vec(U), U ng-by-nv, and
    %   already includes each physical cell mass inverse.
    %
    % See also:
    %   scatterMatrix, CharacteristicElement, data.mesh.Grid
    
    properties (SetAccess = private)
        Space
        CharacteristicElement % Assembly-owned clipping workspace
    end

    properties (Constant)
        ClipMatrixMask = 0b10 % Clipped when assembling matrix
        ClipVectorMask = 0b01 % Clipped when assembling vector
    end
    
    properties (SetAccess = private)
        BcType % Boundary condition type
        Status % Status mask
    end

    properties (SetAccess = private)
        VolumePieces = struct() % Per-assembly characteristic pieces
    end
    
    properties (Access=private)
        Running = false
        AssemblyCommitted = false
    end

    methods
        function obj = SemiLagrangianAssembly(space, bcType)
            % SEMILAGRANGIANASSEMBLY Construct an owned characteristic assembly.
            %
            %   obj = SemiLagrangianAssembly(space, bcType) creates
            %   a semi-Lagrangian assembly object with specified finite element
            %   @a space and boundary condition @a bcType. Valid types are
            %   periodic, dirichlet and reflecting. The last requires a
            %   Cartesian Grid and a mirror-closed d-by-nv velocity matrix.
            %   Validates that the
            %   space uses compatible element and mesh types, then initializes
            %   the assembly status.
            
            arguments
                space {mustBeTransportSpace}
                bcType{mustBeMember(bcType, {'periodic', 'dirichlet', 'reflecting'})}
            end
            
            obj.Space = space;
            obj.CharacteristicElement=characteristicContext(space,bcType,[]);
            obj.assertIdle();
            obj.BcType = bcType;
            obj.Status=0;obj.VolumePieces=struct();
        end
        
        function obj = setBcType(obj, bcType)
            % SETBCTYPE Set boundary condition type for semi-Lagrangian assembly.
            %
            %   obj = setBcType(obj, bcType) sets the boundary condition type
            %   to @a bcType and validates it. Periodic, Dirichlet inflow and
            %   closed specular reflection have distinct characteristic maps.
            
            arguments
                obj mdemat.custom.sldg.SemiLagrangianAssembly
                bcType {mustBeMember(bcType, {'periodic', 'dirichlet', 'reflecting'})}
            end
            
            obj.assertIdle();
            context=characteristicContext(obj.Space,bcType,obj.CharacteristicElement);
            obj.BcType = bcType;
            obj.CharacteristicElement=context;
        end
        
        function obj = reset(obj)
            % RESET Reset assembly status flags.
            %
            %   obj = reset(obj) clears all status flags to indicate that no
            %   clipping operations have been performed. This method should be
            %   called when starting a new time step or when the advection field
            %   changes to ensure proper clipping state management.
            
            arguments
                obj mdemat.custom.sldg.SemiLagrangianAssembly
            end
            
            obj.assertIdle();
            obj.Status = 0;
            obj.VolumePieces = struct();
        end
        
        function G = assembleMatrix(obj, field, tBegin, tEnd)
            % ASSEMBLEMATRIX Assemble semi-Lagrangian transport matrix.
            %
            %   G = assembleMatrix(obj, field, tBegin, tEnd) assembles the
            %   two-time overlap with destination tBegin and source tEnd.
            %   Displacement is field*(tBegin-tEnd). The method clips elements
            %   based on characteristic trajectories and assembles contributions
            %   from Eulerian and upstream integration points.
            %
            %   The signed interval \f$ \Delta t = tBegin - tEnd \f$ and spatial
            %   discretization determine the clipping parameters. Status flags
            %   are updated to track clipping operations.
            %   For reflecting boundaries field is d-by-nv; the result acts
            %   on velocity-major vec(U) and includes the physical mass solve.
            
            arguments
                obj mdemat.custom.sldg.SemiLagrangianAssembly
                field double {mustBeReal,mustBeFinite}
                tBegin (1,1) double {mustBeReal,mustBeFinite}
                tEnd (1,1) double {mustBeReal,mustBeFinite}
            end
            guard=obj.beginAssembly(); %#ok<NASGU>
            if strcmp(obj.BcType,'reflecting')
                count=obj.reflectionSize(field,tBegin,tEnd);
                G=obj.assembleReflectingMatrix(field,tBegin,tEnd);
                obj.VolumePieces=struct('Mode',"reflectingCartesian",'NVelocities',size(field,2));
                obj.Status=bitor(obj.Status,obj.ClipMatrixMask);
                obj.acceptAssembly(G,count,count);
                return
            end
            if isempty(obj.CharacteristicElement)
                if isa(obj.Space.Mesh,'mdemat.data.mesh.Grid')
                    G=obj.assembleGridMatrix(field,tBegin,tEnd);
                    obj.VolumePieces=struct('Mode',"cartesianOverlap");
                else
                    G=obj.assemblePolytopeMatrix(field,tBegin,tEnd);
                    obj.VolumePieces=struct('Mode',"physicalPolytope");
                end
                obj.Status=bitor(obj.Status,obj.ClipMatrixMask);
                obj.acceptAssembly(G,obj.Space.NGlobalDofs);
                return
            end
            
            nd = obj.Space.NDims;
            
            % Parse advection field
            assert(numel(field)==nd,'mdemat:fem:CharacteristicShape', ...
                'Semi-Lagrangian transport requires one constant velocity per axis.');
            field = reshape(field, nd, 1);
            
            % Clipping
            ht = tBegin - tEnd;
            hx = cellfun(@(h) h(1), obj.Space.Mesh.Spacings);
            obj.VolumePieces = obj.clipVolume(field(:),ht,hx(:));
            
            % Update status
            obj.Status = bitor(obj.Status, obj.ClipMatrixMask);
            
            % Assemble global mass matrix
            switch obj.BcType
                case 'periodic'
                    G = obj.assembleMatrixPeriodic();
                case 'dirichlet'
                    G = obj.assembleMatrixDirichlet();
            end
            obj.acceptAssembly(G,obj.Space.NGlobalDofs);
        end
        
        function G = assembleVector(obj, field, tBegin, tEnd, func)
            % ASSEMBLEVECTOR Assemble semi-Lagrangian boundary vector.
            %
            %   G = assembleVector(obj, field, tBegin, tEnd, func) assembles
            %   the boundary contribution vector for semi-Lagrangian transport
            %   with Dirichlet boundary conditions. Handles characteristics that
            %   exit the computational domain by evaluating boundary function
            %   @a func at intersection points.
            %
            %   For periodic boundary conditions, no vector assembly is needed.
            %   Each call owns newly derived pieces for its exact field and
            %   interval; diagnostic status never certifies a shared cache.
            %   Reflecting boundaries accept an omitted/empty func and return
            %   a joint zero vector. Other boundary types retain the explicit
            %   function-handle interface; closed reflection rejects callbacks.
            
            arguments
                obj mdemat.custom.sldg.SemiLagrangianAssembly
                field double {mustBeReal,mustBeFinite}
                tBegin (1,1) double {mustBeReal,mustBeFinite}
                tEnd (1,1) double {mustBeReal,mustBeFinite}
                func = []
            end
            guard=obj.beginAssembly(); %#ok<NASGU>
            if strcmp(obj.BcType,'reflecting')
                count=obj.reflectionSize(field,tBegin,tEnd);
                if ~isempty(func)
                    error('mdemat:sldg:ReflectionBoundaryData','Closed specular reflection has no prescribed inflow callback.');
                end
                G=sparse(count,1);
                obj.VolumePieces=struct('Mode',"reflectingCartesian",'NVelocities',size(field,2));
                obj.Status=bitor(obj.Status,obj.ClipVectorMask);
                obj.acceptAssembly(G,1,count);
                return
            end
            if ~isa(func,'function_handle')
                error('mdemat:sldg:BoundaryFunction','The prescribed-inflow interface requires a boundary function handle.');
            end
            if isempty(obj.CharacteristicElement)
                G=obj.assemblePolytopeVector(field,tBegin,tEnd,func);
                obj.VolumePieces=struct('Mode',"physicalPolytope");
                obj.Status=bitor(obj.Status,obj.ClipVectorMask);
                obj.acceptAssembly(G,1);
                return
            end
            
            % Recompute from this call's field and interval: reset flags are
            % diagnostic only and never certify another assembly's pieces.
            if ~strcmpi(obj.BcType, 'periodic')
                nd = obj.Space.NDims;
                
                % Parse advection field
                assert(numel(field)==nd,'mdemat:fem:CharacteristicShape', ...
                    'Semi-Lagrangian transport requires one constant velocity per axis.');
                field = reshape(field, nd, 1);
                
                % Clipping
                ht = tBegin - tEnd;
                hx = cellfun(@(h) h(1), obj.Space.Mesh.Spacings);
                obj.VolumePieces = obj.clipVolume(field(:),ht,hx(:));
                
                % Update status
                obj.Status = bitor(obj.Status, obj.ClipVectorMask);
            end
            
            % Skip for periodic boundary condition
            if strcmpi(obj.BcType, 'periodic')
                G = sparse(obj.Space.NGlobalDofs,1);
                obj.acceptAssembly(G,1);
                return;
            end
            
            G = obj.assembleVectorDirichlet(field, tBegin, tEnd, func);
            obj.acceptAssembly(G,1);
        end
    end
    
    methods (Access = protected)
        function G=assembleReflectingMatrix(obj,field,tBegin,tEnd)
            % Mirror images couple velocity branches and reflect source
            % reference coordinates before conservative physical projection.
            G=cartesianTransfer(obj.Space,'reflecting',field,tBegin,tEnd);
        end
        function G=assembleGridMatrix(obj,field,tBegin,tEnd)
            % Conservative physical projection on rectangular intersections.
            % Like the polytope stage, this returns M_K^(-1) B_KJ. The old
            % compiled uniform stage instead supplies reference moments;
            % transferEquation obtains its mass from the zero-time transfer.
            G=cartesianTransfer(obj.Space,obj.BcType,field,tBegin,tEnd);
        end
        function G=assemblePolytopeMatrix(obj,field,tBegin,tEnd)
            % Physical overlap is the actual conservative remapping stage.
            G=polytopeTransfer(obj.Space,obj.BcType,field,tBegin,tEnd,[]);
        end
        function G=assemblePolytopeVector(obj,field,tBegin,tEnd,func)
            % Integrate prescribed inflow on first-exit characteristic pieces.
            G=polytopeTransfer(obj.Space,obj.BcType,field,tBegin,tEnd,func);
        end
        function pieces=clipVolume(obj,field,step,spacing)
            pieces=obj.CharacteristicElement.clippedVolume(field,step,spacing);
        end
        function G = assembleMatrixPeriodic(obj)
            % ASSEMBLEMATRIXPERIODIC Assemble matrix for periodic boundary conditions.
            
            G = sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs);
            for i = 1:obj.VolumePieces.n
                %< Compute local mass matrix
                W = obj.VolumePieces.eulerian(i).Weights; % (1, nq)
                V = conj(obj.VolumePieces.eulerian(i).Values); % (nl, nq)
                U = obj.VolumePieces.upstream(i).Values; % (nl, nq)
                L = (V.*W) * U.'; % nl x nl
                
                %< Add contribution to global mass matrix
                IE = 1:obj.Space.NMeshElements;
                ME = obj.Space.Mesh.Indexer.linearToMulti(IE);
                ME = ME + obj.VolumePieces.indexShifts(:, i).';
                JE = obj.Space.Mesh.Indexer.multiToLinear(ME, pad='wrap');
                GP = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L, testElements=IE, trialElements=JE));
                G = G + GP;
            end
        end
        
        function G = assembleMatrixDirichlet(obj)
            % ASSEMBLEMATRIXDIRICHLET Assemble matrix for Dirichlet boundary conditions.
            
            d = obj.Space.NDims;
            G = sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs);
            for i = 1:obj.VolumePieces.n
                %< Compute local mass matrix
                W = obj.VolumePieces.eulerian(i).Weights; % (1, nq)
                V = conj(obj.VolumePieces.eulerian(i).Values); % (nl, nq)
                U = obj.VolumePieces.upstream(i).Values; % (nl, nq)
                L = (V.*W) * U.'; % (nl, nl)
                
                %< Find elements that have at least one interior upstream root
                ME = obj.Space.Mesh.Indexer.generate();
                SE = obj.VolumePieces.indexShifts(:, i).';
                MU = ME + SE;
                mask1 = (MU < 1) .* (2 * (1:d) - 1);
                mask2 = (MU > obj.Space.Mesh.Resolution) .* (2 * (1:d));
                mask = mask1 + mask2;
                mask = sum(mask ~= 0, 2) == 0;
                ME = ME(mask, :);
                if isempty(ME), continue; end
                
                %< Add contribution to global mass matrix
                IE = obj.Space.Mesh.Indexer.multiToLinear(ME, pad='empty');
                JE = obj.Space.Mesh.Indexer.multiToLinear(ME+SE, pad='empty');
                GP = mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,L, testElements=IE, trialElements=JE));
                G = G + GP;
            end
        end
        
        function G = assembleVectorDirichlet(obj, field, tBegin, tEnd, func)
            % ASSEMBLEVECTORDIRICHLET Assemble Dirichlet boundary vector.
            
            np = obj.VolumePieces.n;
            nd = obj.Space.NDims;
            ht = tBegin - tEnd;
            
            G = sparse(obj.Space.NGlobalDofs,1);
            for i = 1:np
                %< Find elements whose pth volume piece exits domain
                ME = obj.Space.Mesh.Indexer.generate();
                SE = obj.VolumePieces.indexShifts(:, i).';
                MU = ME + SE;
                mask1 = (MU < 1) .* (2 * (1:nd) - 1);
                mask2 = (MU > obj.Space.Mesh.Resolution) .* (2 * (1:nd));
                mask = mask1 + mask2;
                mask = sum(mask ~= 0, 2) > 0;
                ME = ME(mask, :);
                IE = obj.Space.Mesh.Indexer.multiToLinear(ME, pad='empty');
                ne = size(ME, 1);
                
                if ne == 0, continue; end
                
                %< Set up characteristic end points
                nq = obj.VolumePieces.eulerian(i).NPoints;
                X1 = zeros(nd+1, ne*nq);
                X2 = zeros(nd+1, ne*nq);
                Xq = obj.VolumePieces.eulerian(i).Nodes;
                X2(1:nd, :) = obj.Space.Mesh.collocate(Xq, IE);
                X2(nd+1, :) = tBegin;
                X1(1:nd, :) = X2(1:nd, :) - ht * field(:);
                X1(nd+1, :) = tEnd;
                
                %< Find boundary intersections of characteristics
                intersector = @mdemat.common.geometry.intersectSegmentPlane;
                bbox = reshape(obj.Space.Mesh.BBox, 2, []);
                % The upstream direction also reverses when integrating
                % over a reversed interval; velocity alone is insufficient.
                bbox = -bbox(2*(1:nd)-(ht*field(:).' > 0));
                Xb = zeros(nd+1, nq*ne);
                distance = Inf(1, nq*ne);
                for d = 1:nd
                    a = zeros(nd+1, 1);
                    a(d) = 1;
                    [X, TF] = intersector(X1, X2, a, bbox(d));
                    columns = find(TF);
                    if isempty(columns), continue; end
                    candidate = abs(X(nd+1, :)-tBegin);
                    accepted = candidate < distance(columns);
                    Xb(:, columns(accepted)) = X(:, accepted);
                    distance(columns(accepted)) = candidate(accepted);
                end
                if any(~isfinite(distance))
                    error('mdemat:fem:MissingInflowIntersection', ...
                        'An upstream point outside the domain has no inflow intersection.');
                end
                
                %< Evaluate boundary function and project to element space
                V = conj(obj.VolumePieces.eulerian(i).Values); % (nl, nq)
                W = obj.VolumePieces.eulerian(i).Weights; % (1, nq)
                U = func(Xb(1:nd, :), t=Xb(nd+1, :)); % (1, nq*ne)
                U = reshape(U, nq, ne);
                L = (V.*W) * U; % (nl, ne)
                GP = mdemat.common.fem.scatterVector(obj.Space,mdemat.common.fem.localLoadBlock(obj.Space,L, testElements=IE));
                G = G + GP;
            end
        end
    end
    methods (Access=private)
        function assertIdle(obj)
            if obj.Running,error('mdemat:sldg:AssemblyRunning','An active characteristic assembly cannot be reset, reconfigured or reentered.');end
        end
        function guard=beginAssembly(obj)
            obj.assertIdle();previousPieces=obj.VolumePieces;previousStatus=obj.Status;
            obj.Running=true;obj.AssemblyCommitted=false;
            guard=onCleanup(@()obj.endAssembly(previousPieces,previousStatus));
        end
        function count=reflectionSize(obj,field,tBegin,tEnd)
            if ~isa(obj.Space.Mesh,'mdemat.data.mesh.Grid')||obj.Space.NDims>3
                error('mdemat:sldg:ReflectingMesh','Specular characteristic transfer requires a one-to-three-dimensional Cartesian Grid.');
            end
            if ~ismatrix(field)||size(field,1)~=obj.Space.NDims||size(field,2)<1
                error('mdemat:sldg:ReflectionVelocityShape','Supply a d-by-nv mirror-closed velocity set.');
            end
            mdemat.common.geometry.reflectionPartners(field);
            if any(~isfinite(field*(tBegin-tEnd)),'all')
                error('mdemat:sldg:Displacement','The characteristic displacement is outside the floating-point range.');
            end
            count=obj.Space.NGlobalDofs*size(field,2);
            if ~isfinite(count)||count>flintmax
                error('mdemat:sldg:MemoryBudget','Joint velocity-space indices exceed exact integer capacity.');
            end
        end
        function acceptAssembly(obj,value,ncolumns,nrows)
            if nargin<4,nrows=obj.Space.NGlobalDofs;end
            if ~isfloat(value)||~isequal(size(value),[nrows,ncolumns])||any(~isfinite(value),'all')
                error('mdemat:sldg:InvalidCandidate','Characteristic assembly produced invalid coefficient axes or values.');
            end
            obj.AssemblyCommitted=true;
        end
        function endAssembly(obj,pieces,status)
            if ~obj.AssemblyCommitted,obj.VolumePieces=pieces;obj.Status=status;end
            obj.Running=false;obj.AssemblyCommitted=false;
        end
    end

end

function context=characteristicContext(space,bcType,previous)
% Keep the historical uniform moment route, including after a BC change.
context=[];
if strcmp(bcType,'reflecting')
    if ~isa(space.Mesh,'mdemat.data.mesh.Grid')||space.NDims>3
        error('mdemat:sldg:ReflectingMesh','Specular characteristic transfer requires a one-to-three-dimensional Cartesian Grid.');
    end
elseif isa(space.Mesh,'mdemat.data.mesh.Grid')&&space.Mesh.IsUniform&&isempty(space.Element.Recipe)
    if isempty(previous),context=mdemat.custom.sldg.CharacteristicElement(space.Element);
    else,context=previous;end
end
end

function mustBeTransportSpace(x)
if ~isa(x, 'mdemat.common.fem.Space')||~isscalar(x)
    error('mdemat:sldg:Space','Supply a concrete finite-element space.');
end
scalar=x.Conformity=="L2"&&x.Element.ValueShape==1;
tensor=isa(x.Mesh,'mdemat.data.mesh.Grid')&&isa(x.Element.Geometry,'mdemat.data.geometry.Orthotope');
simplex=isa(x.Mesh,'mdemat.data.mesh.Triangulation')&& ...
    (x.NDims==1||isa(x.Element.Geometry,'mdemat.data.geometry.Simplex'));
if ~(scalar&&(tensor||simplex))||(~(tensor&&x.Mesh.IsUniform&&isempty(x.Element.Recipe))&&x.NDims>3)
    error('mdemat:sldg:Space','Use a scalar L2 affine simplex or Cartesian space in one to three dimensions.');
end
end
