classdef Space < handle
    %SPACE Finite-element space with family-correct canonical dual incidence.
    %   L2 uses independent cell rows. Other declared families share their
    %   vertex/edge/face duals. Geometry and orientation corrections belong
    %   to cellTabulation; gather/scatter associates canonical dual IDs.
    %   Tensor H1 Lagrange/Grid incidence is implicit: global node ranks use
    %   first-coordinate-fast ordering, while local rows retain recipe order.
    %   Full topology and explicit DoF expansion have 512 MiB default budgets.
    %
    %   See also mdemat.common.fem.scatterMatrix, mdemat.data.mesh.Mesh.

    properties (SetAccess = private)
        Mesh % Geometric topology and affine maps
        Element % Local reference element
        Conformity
        Identity
        DofMap
    end

    properties (Dependent)
        NDims
        NMeshElements
        NLocalDofs % Number of local degrees of freedom
        NGlobalDofs % Number of global degrees of freedom
        Topology
    end
    properties (Access=private)
        TopologyValue = []
    end

    methods

        function obj = Space(mesh, element, options)
            %SPACE Bind an existing mesh and compatible reference element.
            %
            %   obj = Space(mesh, element) creates a finite
            %   element space defined by the specified mesh and finite
            %   element.

            arguments
                mesh mdemat.data.mesh.Mesh
                element mdemat.common.fem.Element
                options.conformity (1,1) string = element.Conformity
            end

            obj.Mesh = mesh;
            validateReferenceDomain(mesh, element);
            obj.Element = element;
            obj.Conformity=options.conformity;
            obj.Identity=string(tempname);
            allowed=["L2","H1","H2","Hdiv","Hcurl","nonconformingH1","nonconformingH2"];
            assert(ismember(obj.Conformity,allowed),'mdemat:fem:Conformity','Unsupported conformity.');
            assert(obj.Conformity=="L2" || obj.Conformity==element.Conformity, ...
                'mdemat:fem:Conformity','The element dual does not provide the requested trace condition.');
            if obj.Conformity=="L2"
                assert(isfinite(element.NDofs*mesh.NElements)&&element.NDofs*mesh.NElements<=flintmax, ...
                    'mdemat:fem:DofCapacity','Cell-local IDs exceed exact integer capacity.');
                obj.DofMap=struct('Kind',"cellLocal",'CellDofs',[], ...
                    'NGlobalDofs',element.NDofs*mesh.NElements);
            elseif isTensorNodalGrid(mesh,element,obj.Conformity)
                obj.DofMap=tensorNodalMap(mesh,element);
            else
                assert(~isempty(element.Recipe),'mdemat:fem:Conformity','An explicit entity dual is required.');
                topology=obj.Topology;nl=element.NDofs;ne=mesh.NElements;
                map=zeros(nl,ne);offset=0;duals=element.Recipe.Dofs;
                for dimension=0:mesh.NDims
                    selected=find([duals.EntityDimension]==dimension);
                    if isempty(selected),continue;end
                    counts=zeros(numel(topology.Entities{dimension+1}),1);
                    for a=selected
                        ids=topology.CellEntities{dimension+1}(:,duals(a).EntityIndex);
                        counts(ids)=max(counts(ids),duals(a).Slot);
                    end
                    starts=offset+[1;1+cumsum(counts(1:end-1))];
                    for a=selected
                        ids=topology.CellEntities{dimension+1}(:,duals(a).EntityIndex);
                        map(a,:)=starts(ids).'+duals(a).Slot-1;
                    end
                    offset=offset+sum(counts);
                end
                assert(all(map>=1,'all'),'mdemat:fem:DofMap','Incomplete entity DoF assignment.');
                obj.DofMap=struct('Kind',"entity",'CellDofs',map,'NGlobalDofs',offset);
            end
        end

        function n = get.NDims(obj), n = obj.Mesh.NDims; end

        function n = get.NMeshElements(obj), n = obj.Mesh.NElements; end

        function n = get.NLocalDofs(obj)
            % GET.NLOCALDOFS Get the number of degrees of freedom per
            % element.

            n = obj.Element.NDofs;
        end

        function n = get.NGlobalDofs(obj)
            % GET.NGLOBALDOFS Get the total number of degrees of freedom.

            n = obj.DofMap.NGlobalDofs;
        end

        function topology=get.Topology(obj)
            if isempty(obj.TopologyValue),obj.TopologyValue=obj.Mesh.topology();end
            topology=obj.TopologyValue;
        end

        function ids=dofIndices(obj,elements)
            % Explicit ID expansion is bounded; selected queries stay small
            % even when tensor nodal incidence is held implicitly.
            if nargin<2
                enforceDofExpansion(obj.NLocalDofs,obj.NMeshElements);
                elements=(1:obj.NMeshElements).';
            end
            enforceDofExpansion(obj.NLocalDofs,numel(elements));
            elements=validElements(obj,elements);
            if obj.DofMap.Kind=="cellLocal"
                ids=(1:obj.NLocalDofs).'+(elements.'-1)*obj.NLocalDofs;
            elseif obj.DofMap.Kind=="tensorNodal"
                enforceDofExpansion(obj.NLocalDofs,numel(elements));
                multi=obj.Mesh.Indexer.linearToMulti(elements);
                ranks=obj.DofMap.LocalRanks;shape=obj.DofMap.NodeResolution;
                stride=[1,cumprod(shape(1:end-1))];
                ids=ones(obj.NLocalDofs,numel(elements));
                for axis=1:obj.NDims
                    ids=ids+(ranks(:,axis)+obj.DofMap.Degree*(multi(:,axis).'-1))*stride(axis);
                end
            else
                ids=obj.DofMap.CellDofs(:,elements);
            end
        end

        function geometry=cellGeometry(obj,cellId)
            assert(isscalar(cellId)&&isfinite(cellId)&&cellId==fix(cellId)&& ...
                cellId>=1&&cellId<=obj.NMeshElements,'mdemat:fem:CellId','Invalid cell ID.');
            if isa(obj.Mesh,'mdemat.data.mesh.Grid')
                geometry=gridCellGeometry(obj,cellId);return
            end
            topology=obj.Topology;ids=topology.Cells(cellId,:);
            vertices=topology.Vertices(:,ids);d=obj.NDims;
            if isempty(obj.Element.Recipe)
                reference=obj.Element.Geometry.Vertices;
            else
                reference=obj.Element.Recipe.ReferenceVertices;
            end
            jacobian=(vertices(:,2:d+1)-vertices(:,1))/(reference(:,2:d+1)-reference(:,1));
            origin=vertices(:,1)-jacobian*reference(:,1);entities=cell(1,d+1);
            for dimension=0:d
                map=topology.CellEntities{dimension+1}(cellId,:);rows=cell(1,numel(map));
                for j=1:numel(map)
                    value=topology.Entities{dimension+1}(map(j));
                    [found,localIndices]=ismember(value.VertexIds,ids);
                    assert(all(found),'mdemat:fem:EntityIncidence','An entity must belong to its cell.');
                    value.ReferenceVertices=reference(:,localIndices);
                    value.OutwardNormal=value.Normal;
                    if dimension==d-1 && dot(value.Normal,mean(value.Vertices,2)-mean(vertices,2))<0
                        value.OutwardNormal=-value.Normal;
                    end
                    value.EntityId=map(j);rows{j}=value;
                end
                entities{dimension+1}=rows;
            end
            geometry=struct('Origin',origin,'Jacobian',jacobian,'Determinant',det(jacobian), ...
                'Vertices',vertices,'CellId',cellId,'Entities',{entities});
        end

        function weights = integrationWeights(obj)
            % INTEGRATIONWEIGHTS Physical integral of each global basis mode.
            %
            %   The ng-by-1 column follows localToGlobal ordering. For an
            %   affine element map F_K and basis phi_j on the reference
            %   element, ell_(K,j) = |det J_K| * sum_q w_q*phi_j(xi_q).
            %   Thus weights.'*C integrates each coefficient column of C;
            %   the transpose is not conjugated, even for a complex basis.

            arguments
                obj mdemat.common.fem.Space
            end

            if ~isempty(obj.Element.Recipe)
                weights=conj(mdemat.common.fem.assembleLoad(obj,eye(obj.Element.ValueShape)));
                return
            end

            assert(all(~isempty(obj.Element.Volume), 'all'), ...
                   'mdemat:common:fem:DiscontinuousSpace:UnsupportedElement', '%s', 'Physical integration requires a volume quadrature.');
            volume = obj.Element.volumeData();
            values = obj.Element.eval(volume.Nodes,eye(obj.NLocalDofs));
            referenceIntegrals = values * volume.Weights(:);
            determinants = abs(obj.Mesh.computeElementJacobianDeterminants());
            if isscalar(determinants)
                determinants = repmat(determinants, obj.NMeshElements, 1);
            end
            weights = kron(determinants(:), referenceIntegrals);
        end

        function Y = eval(obj, xRef, C, options)
            % EVAL Evaluate finite element functions in the mesh space.
            %
            %   Y = eval(obj, xRef, C) evaluates the piecewise
            %   function defined by coefficients @a C at reference points
            %   @a xRef on all elements.
            %
            %   Y = eval(obj, xRef, C, EI=EI) evaluates on specified elements @a EI.
            %   C has global or selected-element rows. coefficientLayout='auto'
            %   recognizes the row count and favors selected rows when both
            %   interpretations coincide; 'global' explicitly reorders all rows.

            arguments
                obj mdemat.common.fem.Space
                xRef {mustBeNumeric}
                C {mustBeNumeric}
                options.EI {mustBeInteger, mustBePositive} = (1:obj.NMeshElements).'
                options.coefficientLayout {mustBeMember(options.coefficientLayout, ...
                                                        {'auto', 'global', 'selected'})} = 'auto'
            end

            EI = options.EI(:);

            if isempty(xRef)
                [xRef,~]=referenceSamples(obj);
            end

            ne = size(EI, 1);
            np = size(xRef, 2);
            nl = obj.NLocalDofs;
            layout=options.coefficientLayout;
            if ~isempty(obj.Element.Recipe)&&strcmp(layout,'auto'),layout='global';end
            C = selectCoefficients(obj, C, EI, layout);
            if ne == 0
                Y = zeros(0, size(C, 2), 'like', C);
                return
            end
            if ~isempty(obj.Element.Recipe)
                assert(obj.Element.ValueShape==1,'mdemat:fem:ValueShape','Use evaluateField for intrinsic vector values.');
                tab=mdemat.common.fem.cellTabulation(obj,xRef,elements=EI,derivativeOrder=0);
                C=reshape(C,nl,ne,[]);Y=zeros(np,ne,size(C,3),'like',C);
                for k=1:ne
                    basis=reshape(tab.Values(:,:,:,k),nl,np);
                    Y(:,k,:)=reshape(basis.'*reshape(C(:,k,:),nl,[]),np,1,[]);
                end
                Y=reshape(Y,np*ne,[]);return
            end
            C = reshape(C, nl, []);
            Y = obj.Element.eval(xRef, C); % < ne*nc x np
            Y = reshape(Y.', np * ne, []);
        end

        function Y = diff(obj, xRef, C, order, options)
            % DIFF Differentiate finite element functions in the
            % mesh space.
            %
            %   Y = diff(obj, xRef, C, order) differentiates
            %   piecewise function defined by coefficients @a C at
            %   reference points @a xRef on all elements.
            %
            %   Y = diff(obj, xRef, C, order, EI=EI) differentiates on
            %   specified elements @a EI.
            %   Derivatives are with respect to reference coordinates xRef.
            %   Coefficient row selection follows eval's coefficientLayout.

            arguments
                obj mdemat.common.fem.Space
                xRef {mustBeNumeric}
                C {mustBeNumeric}
                order {mustBeInteger, mustBeNonnegative}
                options.EI {mustBeInteger, mustBePositive} = (1:obj.NMeshElements).'
                options.coefficientLayout {mustBeMember(options.coefficientLayout, ...
                                                        {'auto', 'global', 'selected'})} = 'auto'
            end

            EI = options.EI(:);

            if isempty(xRef)
                [xRef,~]=referenceSamples(obj);
            end

            ne = size(EI, 1);
            np = size(xRef, 2);
            nl = obj.NLocalDofs;
            layout=options.coefficientLayout;
            if ~isempty(obj.Element.Recipe)&&strcmp(layout,'auto'),layout='global';end
            C = selectCoefficients(obj, C, EI, layout);
            if ne == 0
                Y = zeros(0, size(C, 2), 'like', C);
                return
            end
            if ~isempty(obj.Element.Recipe)
                assert(obj.Element.ValueShape==1,'mdemat:fem:ValueShape','Use evaluateGradient/evaluateHessian for intrinsic vector fields.');
                assert(isvector(order)&&numel(order)==obj.NDims&&sum(order)<=2, ...
                    'mdemat:fem:DerivativeOrder','Native compatibility derivatives require one Cartesian reference multi-index of total order at most two.');
                if sum(order)==0,Y=obj.eval(xRef,C,EI=EI,coefficientLayout='selected');return;end
                tab=mdemat.common.fem.cellTabulation(obj,xRef,elements=EI,derivativeOrder=sum(order));
                C=reshape(C,nl,ne,[]);Y=zeros(np,ne,size(C,3),'like',C);axes=find(order);
                if sum(order)==2&&numel(axes)==1,axes=[axes,axes];end
                for cell=1:ne
                    g=obj.cellGeometry(EI(cell));basis=zeros(nl,np);
                    if sum(order)==1
                        for a=1:obj.NDims
                            basis=basis+g.Jacobian(a,axes)*reshape(tab.Gradients(:,1,a,:,cell),nl,np);
                        end
                    else
                        for a=1:obj.NDims
                            for b=1:obj.NDims
                                basis=basis+g.Jacobian(a,axes(1))*g.Jacobian(b,axes(2))*reshape(tab.Hessians(:,a,b,:,cell),nl,np);
                            end
                        end
                    end
                    Y(:,cell,:)=reshape(basis.'*reshape(C(:,cell,:),nl,[]),np,1,[]);
                end
                Y=reshape(Y,np*ne,[]);return
            end
            C = reshape(C, nl, []);
            Y = obj.Element.diff(xRef, C, order); % < ne*nc x np
            Y = reshape(Y.', np * ne, []);
        end

        function Y = feval(obj, f, xRef, options)
            % FEVAL Evaluate analytical function on mesh elements.
            %
            %   Y = feval(obj, f, xRef) evaluates the analytical function
            %   @a f at reference points @a xRef mapped to physical
            %   coordinates on all elements.
            %
            %   Y = feval(obj, f, xRef, EI=EI) evaluates on specified
            %   elements @a EI.
            %
            %   Y = feval(obj, f, xRef, args=args) passes additional
            %   arguments to the function @a f.

            arguments
                obj mdemat.common.fem.Space
                f {mustBeA(f, {'numeric', 'function_handle'})}
                xRef {mustBeNumeric}
                options.EI {mustBeInteger, mustBePositive} = (1:obj.NMeshElements).'
                options.args = {}
            end

            EI = options.EI(:);

            if ~isempty(obj.Element.Recipe)
                if isempty(xRef),[xRef,~]=referenceSamples(obj);end
                X=physicalCoordinates(obj,xRef,EI);
            else
                X=obj.Mesh.collocate(xRef,EI);
            end
            Y = evaluateField(f, X, options.args);
        end

        function A = mean(obj, f, options)
            % MEAN Compute the normalized quadrature mean on each element.
            %
            %   A = mean(obj, f) divides the reference quadrature integral
            %   by its measure. An affine physical Jacobian cancels in this
            %   quotient. This is distinct from referenceIntegral and from
            %   the physical coefficient integral integrationWeights().'*C.
            %
            %   A = mean(obj, f, EI=EI) computes over specified elements @a EI.
            %
            %   A = mean(obj, f, args=args) passes additional arguments to
            %   function @a f.

            arguments
                obj mdemat.common.fem.Space
                f {mustBeA(f, {'numeric', 'function_handle'})}
                options.EI {mustBeInteger, mustBePositive} = (1:obj.NMeshElements).'
                options.args = {}
            end

            [~,weights]=referenceSamples(obj);measure=sum(weights);
            assert(isfinite(measure) && measure ~= 0, ...
                'mdemat:fem:InvalidMeanMeasure', ...
                'A normalized mean requires a finite nonzero quadrature measure.');
            A = obj.referenceIntegral(f, EI=options.EI, args=options.args) / measure;
        end

        function A = referenceIntegral(obj, f, options)
            %REFERENCEINTEGRAL Integrate each cell in reference coordinates.
            %   Rows follow EI (including repetitions), columns are fields.
            %   No physical Jacobian or measure normalization is applied.
            arguments
                obj mdemat.common.fem.Space
                f {mustBeA(f, {'numeric', 'function_handle'})}
                options.EI {mustBeInteger, mustBePositive} = (1:obj.NMeshElements).'
                options.args = {}
            end

            EI = options.EI(:);

            ne = size(EI, 1);
            [xRef,wRef]=referenceSamples(obj);np=size(xRef,2);
            if ~isempty(obj.Element.Recipe)
                X=physicalCoordinates(obj,xRef,EI);
            else
                X=obj.Mesh.collocate(xRef,EI);
            end
            values = evaluateField(f, X, options.args);
            if ne == 0
                A = zeros(0, size(values, 2), 'like', values);
                return
            end
            F = reshape(values, np, ne * size(values, 2));
            A = wRef * F;
            A = reshape(A, ne, size(values, 2));
        end

        function U = fit(obj, f, options)
            % FIT Fit a function within the finite element space.
            %
            %   U = fit(obj, f) fits the function @a f onto the finite
            %   element space over all elements using the appropriate
            %   fitting method.
            %
            %   U = fit(obj, f, EI=EI) fits over specified elements @a EI.
            %
            %   U = fit(obj, f, args=args) passes additional arguments to
            %   function @a f. X=X supplies physical sample coordinates in
            %   the configured quadrature/design order for selected elements.
            %   Native recipes apply canonical interpolation to a callback or
            %   analytic jet and return global canonical coefficients. Their
            %   derivative duals require explicit Gradient/Hessian callbacks.

            arguments
                obj mdemat.common.fem.Space
                f {mustBeA(f, {'numeric', 'function_handle', 'struct'})}
                options.EI {mustBeInteger, mustBePositive} = (1:obj.NMeshElements).'
                options.X = []
                options.args = {}
            end

            EI = validElements(obj,options.EI);
            if ~isempty(obj.Element.Recipe)
                assert(isempty(options.X),'mdemat:fem:CanonicalInterpolation', ...
                    'Native fit applies canonical duals to a callback or explicit jet; arbitrary sample coordinates do not define these duals.');
                jet=adaptNativeField(f,options.args,obj.Element.ValueShape,obj.NDims);
                U=mdemat.common.fem.interpolateField(obj,jet,elements=EI.');return
            end
            assert(~isstruct(f),'mdemat:fem:InvalidField','Explicit reference expansions accept numeric fields or callbacks.');

            ne = size(EI, 1);
            nl = obj.NLocalDofs;
            volume = obj.Element.volumeData();
            if isempty(options.X)
                xRef = volume.Nodes;
                X = obj.Mesh.collocate(xRef, EI);
            else
                X = options.X;
                assert(all(isnumeric(X) && size(X, 1) == obj.NDims, 'all'), ...
                       'mdemat:common:fem:DiscontinuousSpace:InvalidInput', '%s', 'Explicit points must have NDims rows.');
                assert(all(size(X, 2) == volume.NPoints * ne, 'all'), ...
                       'mdemat:common:fem:DiscontinuousSpace:InvalidInput', '%s', 'Explicit points must match the configured element samples.');
            end

            U = evaluateField(f, X, options.args);
            if ne == 0
                U = zeros(0, size(U, 2), 'like', U);
                return
            end
            A = obj.Element;
            % Keep points first and combine cell/field batches in columns.
            % A two-dimensional view also preserves legitimate sparse data;
            % the approximator owns one reference-cell representation.
            U = reshape(U,volume.NPoints,[]);
            F = A.coefficientSamples(U);

            U = A.solveFunctionals(F);
            U = reshape(U, nl * ne, []);
        end

        function newObj = refine(obj, nLevels)
            % REFINE Create refined finite element space.
            %
            %   newObj = refine(obj, nLevels) creates a refined finite
            %   element space.

            arguments
                obj mdemat.common.fem.Space
                nLevels (1, 1) double {mustBeFinite, mustBeReal, mustBeInteger, mustBeNonnegative}
            end

            newMesh = mdemat.common.geometry.refineMesh(obj.Mesh, nLevels);
            newObj = mdemat.common.fem.Space(newMesh, obj.Element,conformity=obj.Conformity);
        end

    end
end

function coefficients = selectCoefficients(space, coefficients, elements, layout)
    assert(all(elements <= space.NMeshElements), 'MdeMat:Fem:IndexRange', ...
           'Selected element index is out of range.');
    selectedRows = space.NLocalDofs * numel(elements);
    globalRows = space.NGlobalDofs;
    if isrow(coefficients) && (selectedRows > 1 || ...
                               (strcmp(layout, 'global') && globalRows > 1))
        coefficients = coefficients(:);
    end
    useGlobal = strcmp(layout, 'global') || (strcmp(layout, 'auto') && ...
                                             size(coefficients, 1) == globalRows && globalRows ~= selectedRows);
    if useGlobal
        assert(size(coefficients, 1) == globalRows, 'MdeMat:Fem:CoefficientShape', ...
               'Global coefficient data requires NGlobalDofs rows.');
        indices=space.dofIndices(elements);
        coefficients = coefficients(indices(:), :);
    else
        assert(size(coefficients, 1) == selectedRows, 'MdeMat:Fem:CoefficientShape', ...
               'Selected coefficient data requires NLocalDofs times selected-element rows.');
    end
end

function values = evaluateField(field, coordinates, args)
    % Map the public components-by-points convention to FE points-by-fields.
    % Keep recognizable older points-by-fields/packed-vector callbacks readable.
    % A square matrix follows the public convention, rather than guessing axes.
    nPoints = size(coordinates, 2);
    if isnumeric(field)
        if isempty(field) || ~isvector(field) || any(~isfinite(field))
            error('mdemat:fem:InvalidField', 'Numeric fields must be scalar or vector constants.');
        end
        values = repmat(field(:).', nPoints, 1);
        return
    end
    values = field(coordinates, args{:});
    if nPoints == 0
        if isnumeric(values) && ismatrix(values) && size(values, 2) == 0
            values = values.';
            return
        elseif isnumeric(values) && isscalar(values)
            values = zeros(0, 1, 'like', values);
            return
        end
    end
    if ~isnumeric(values) || isempty(values) || ~ismatrix(values) || any(~isfinite(values),'all')
        error('mdemat:fem:InvalidField', 'A field must return a numeric sample matrix.');
    end
    if isscalar(values)
        values = repmat(values, nPoints, 1);
    elseif isvector(values) && mod(numel(values), nPoints) == 0
        values = reshape(values, nPoints, []);
    elseif size(values, 2) == nPoints
        values = values.';
    elseif size(values, 1) ~= nPoints
        error('mdemat:fem:InvalidFieldShape', ...
              'Field samples require one column per point (or a recognizable legacy layout).');
    end
end

function validateReferenceDomain(mesh, element)
    g = element.Geometry;
    d = mesh.NDims;
    if ~isempty(element.Recipe)
        if isa(mesh,'mdemat.data.mesh.Grid')
            names=["interval","quadrilateral","hexahedron"];cellType=names(d);
        elseif isa(mesh,'mdemat.data.mesh.Triangulation')
            names=["interval","triangle","tetrahedron"];cellType=names(d);
        else
            cellType=mesh.cellType();
        end
        assert(g.NDims==d && cellType==element.CellType, ...
            'mdemat:fem:CellMismatch','The mesh cell and finite-element recipe must agree.');
        return
    end
    valid = g.NDims == d;
    if isa(mesh, 'mdemat.data.mesh.Grid')
        valid = valid && isa(g, 'mdemat.data.geometry.Orthotope') && ...
            isequal(g.Lower, -0.5 * ones(1, d)) && isequal(g.Upper, 0.5 * ones(1, d));
    elseif isa(mesh, 'mdemat.data.mesh.Triangulation')
        valid = valid && isa(g, 'mdemat.data.geometry.Simplex') && isequal(g.Vertices, [zeros(d, 1), eye(d)]);
    end
    assert(valid, 'mdemat:common:fem:DiscontinuousSpace:ReferenceDomainMismatch', ...
           'Mesh mapping and element reference domain must agree.');
    if ~isempty(element.Volume)
        nodes = element.Volume.Nodes;
        assert(size(nodes, 1) == d && all(g.isInside(nodes) | g.isOnBoundary(nodes), 'all'), ...
               'mdemat:common:fem:DiscontinuousSpace:ReferenceDomainMismatch', ...
               'Volume nodes must use the mesh reference domain.');
    end
    if ~isempty(element.Flux)
        assert(element.NFluxes == g.NFaces, ...
               'mdemat:common:fem:DiscontinuousSpace:ReferenceDomainMismatch', 'Local face count does not agree.');
        for face = 1:element.NFluxes
            nodes = element.Flux(face).Nodes;
            if isa(g, 'mdemat.data.geometry.Simplex')
                barycentric = g.cartesianToBarycentric(nodes);
                valid = all(abs(barycentric(face, :)) <= 128 * eps) && all(barycentric >= -128 * eps, 'all');
            else
                axis = ceil(face / 2);
                endpoint = (1 - 2 * mod(face, 2)) / 2;
                valid = size(nodes, 1) == d && all(abs(nodes(axis, :) - endpoint) <= 128 * eps) && ...
                    all(nodes >= -0.5 - 128 * eps & nodes <= 0.5 + 128 * eps, 'all');
            end
            assert(valid, 'mdemat:common:fem:DiscontinuousSpace:ReferenceDomainMismatch', ...
                   'Flux nodes must use the matching oriented local face.');
        end
    end
end

function ids=validElements(space,ids)
assert(isnumeric(ids)&&isreal(ids)&&(isvector(ids)||isempty(ids))&& ...
    all(isfinite(ids))&&all(ids==fix(ids))&&all(ids>=1&ids<=space.NMeshElements), ...
    'mdemat:fem:CellSelection','Cell selections require valid finite integer IDs.');
ids=double(ids(:));
end

function yes=isTensorNodalGrid(mesh,element,conformity)
yes=isa(mesh,'mdemat.data.mesh.Grid')&&conformity=="H1"&& ...
    ~isempty(element.Recipe)&&element.Family=="Lagrange";
end
function map=tensorNodalMap(mesh,element)
% Tensor node ranks follow entity incidence and interior slot ranks, never
% rounded physical coordinates. The first global coordinate varies fastest.
r=element.Recipe;p=r.Degree;d=mesh.NDims;ranks=zeros(r.NDofs,d);
for row=1:r.NDofs
    q=r.Dofs(row);ids=r.Entities{q.EntityDimension+1}{q.EntityIndex};v=r.ReferenceVertices(:,ids);
    free=find(max(v,[],2)>min(v,[],2));fixed=setdiff(1:d,free);
    ranks(row,fixed)=p*(v(fixed,1).'>0);
    for j=1:numel(free)
        ranks(row,free(j))=1+mod(floor((q.Slot-1)/(p-1)^(j-1)),p-1);
    end
end
shape=p*mesh.Resolution+1;n=prod(shape);
assert(isfinite(n)&&n<=flintmax,'mdemat:fem:DofCapacity','Tensor nodal IDs exceed exact integer capacity.');
map=struct('Kind',"tensorNodal",'CellDofs',[],'NGlobalDofs',n, ...
    'Degree',p,'NodeResolution',shape,'LocalRanks',ranks);
end
function enforceDofExpansion(nlocal,ncells)
% Explicit materialization has the same bounded semantics as full topology.
assert(8*nlocal*ncells<=512*1024^2,'mdemat:fem:DofExpansionBudget', ...
    'Requested DoF index expansion exceeds 512 MiB; select cells in bounded batches.');
end
function geometry=gridCellGeometry(space,cellId)
% Selected-cell affine geometry uses Grid's proven map and vertex incidence.
mesh=space.Mesh;d=space.NDims;names=["interval","quadrilateral","hexahedron"];
t=mdemat.data.mesh.referenceCell(names(d));resolution=mesh.Resolution;
multi=mesh.Indexer.linearToMulti(cellId);stride=[1,cumprod(resolution(1:end-1)+1)];
ids=ones(1,2^d);
for axis=1:d,ids=ids+(multi(axis)-1+bitget(0:2^d-1,axis))*stride(axis);end
if isempty(space.Element.Recipe)
    box=space.Element.Geometry.BBox;lower=reshape(box(1:2:end),[],1);upper=reshape(box(2:2:end),[],1);
    reference=(t.Vertices+.5).*(upper-lower)+lower;
else,reference=space.Element.Recipe.ReferenceVertices;lower=min(reference,[],2);upper=max(reference,[],2);end
jacobian=mesh.computeElementJacobians(cellId)/diag(upper-lower);
center=mesh.collocate(zeros(d,1),cellId);origin=center-jacobian*((lower+upper)/2);
vertices=mesh.collocate(t.Vertices,cellId);entities=cell(1,d+1);
for dimension=0:d
    rows=cell(1,numel(t.Entities{dimension+1}));
    for j=1:numel(rows)
        local=t.Entities{dimension+1}{j};globalIds=canonicalGridVertices(ids(local),dimension);
        [~,indices]=ismember(globalIds,ids);ref=reference(:,indices);physical=vertices(:,indices);
        [b,A]=referenceEmbedding(ref,dimension);
        physicalA=jacobian*A;physicalOrigin=origin+jacobian*b;
        [frame,normal,measure]=gridEntityFrame(physicalA,dimension,d,size(ref,2));
        outward=normal;
        if dimension==d-1
            % Reference support planes determine the sign without subtracting
            % almost equal translated physical vertices.
            displacement=jacobian*(mean(ref,2)-(lower+upper)/2);
            if dot(normal,displacement)<0,outward=-normal;end
        end
        free=find(max(ref,[],2)>min(ref,[],2));anchor=multi-1;
        % FIND supplies unique axis IDs; direct deletion preserves their
        % sorted complement without a general-purpose set operation.
        fixed=1:d;fixed(free)=[];
        anchor(fixed)=anchor(fixed)+(ref(fixed,1).'>((lower(fixed)+upper(fixed))/2).');
        kind="simplex";if numel(globalIds)>dimension+1,kind="tensor";end
        value=struct('VertexIds',globalIds,'Vertices',physical,'ReferenceVertices',ref, ...
            'Dimension',dimension,'Type',kind,'TangentFrame',frame,'Normal',normal, ...
            'Measure',measure,'OutwardNormal',outward,'EntityId',gridEntityId(resolution,anchor,dimension,free), ...
            'PhysicalEmbeddingOrigin',physicalOrigin,'PhysicalEmbeddingJacobian',physicalA);
        rows{j}=value;
    end
    entities{dimension+1}=rows;
end
geometry=struct('Origin',origin,'Jacobian',jacobian,'Determinant',det(jacobian), ...
    'Vertices',vertices,'CellId',cellId,'Entities',{entities});
end
function ids=canonicalGridVertices(ids,k)
if k==2&&numel(ids)==4
    [~,start]=min(ids);ids=circshift(ids,[0,1-start]);
    if ids(2)>ids(4),ids=ids([1,4,3,2]);end
elseif numel(ids)==k+1||k==1,ids=sort(ids);end
end
function [b,A]=referenceEmbedding(v,k)
if k==0,b=v(:,1);A=zeros(size(v,1),0);
elseif k==1,b=mean(v,2);A=v(:,2)-v(:,1);
elseif numel(v(1,:))==k+1,b=v(:,1);A=v(:,2:k+1)-b;
elseif k==2,A=[v(:,2)-v(:,1),v(:,4)-v(:,1)];b=mean(v,2);
else,A=[v(:,2)-v(:,1),v(:,3)-v(:,1),v(:,5)-v(:,1)];b=mean(v,2);end
end
function [frame,normal,measure]=gridEntityFrame(A,k,d,nvertices)
normal=[];
if k==0,frame=zeros(d,0);measure=1;if d==1,normal=1;end;return;end
[frame,R]=qr(A,0);sgn=sign(diag(R));sgn(sgn==0)=1;frame=frame.*sgn.';
measure=prod(abs(diag(R)));if nvertices==k+1,measure=measure/factorial(k);end
if k==d-1
    if d==2,normal=[frame(2,1);-frame(1,1)];
    elseif d==3,normal=cross(frame(:,1),frame(:,2));normal=normal/norm(normal);end
end
end
function id=gridEntityId(resolution,anchor,dimension,free)
% UNIQUE(sort(vertex tuples),'rows') orders by the minimum vertex, then by
% free-axis tuples. Count earlier anchors analytically in that same order.
d=numel(resolution);
% A scalar first argument selects NCHOOSEK's binomial-coefficient overload:
% nchoosek(1,0) is 1, whereas the sole zero-axis subset is a 1-by-0 row.
if dimension==0,sets=zeros(1,0);else,sets=nchoosek(1:d,dimension);end
before=0;rank=0;ownRank=0;
for row=1:size(sets,1)
    axes=sets(row,:);shape=resolution+1;shape(axes)=resolution(axes);
    for axis=d:-1:1
        if all(anchor(axis+1:end)<shape(axis+1:end))
            before=before+min(anchor(axis),shape(axis))*prod(shape(1:axis-1));
        end
    end
    if all(anchor<shape)
        rank=rank+1;
        if isequal(reshape(axes,1,[]),reshape(free,1,[])),ownRank=rank;end
    end
end
assert(ownRank>0,'mdemat:fem:EntityIncidence','The canonical Grid entity has no valid anchor/free-axis incidence.');
id=before+ownRank;
end
function [xi,w]=referenceSamples(space)
if isempty(space.Element.Recipe),volume=space.Element.volumeData();xi=volume.Nodes;w=volume.Weights;
else,[xi,w]=mdemat.common.fem.referenceRule(space.Element.CellType,2*space.Element.EmbeddedSuperdegree+2);end
end
function X=physicalCoordinates(space,xi,elements)
elements=validElements(space,elements);nq=size(xi,2);X=zeros(space.NDims,nq,numel(elements));
assert(size(xi,1)==space.NDims&&isreal(xi)&&all(isfinite(xi(:))), ...
    'mdemat:fem:TabulationPoints','Reference coordinates have invalid axes or values.');
for k=1:numel(elements),g=space.cellGeometry(elements(k));X(:,:,k)=g.Origin+g.Jacobian*xi;end
X=reshape(X,space.NDims,nq*numel(elements));
end
function jet=adaptNativeField(field,args,nv,d)
if isstruct(field)
    jet=struct();names=["Value","Gradient","Hessian"];
    for order=0:2
        name=names(order+1);
        if isfield(field,name)
            callback=field.(name);jet.(name)=@(X)nativeSamples(callback,X,args,[nv,repmat(d,1,order)]);
        end
    end
else,jet=@(X)nativeSamples(field,X,args,nv);end
end
function values=nativeSamples(field,X,args,shape)
d=size(X,1);nq=size(X,2);n=prod(shape);
if isa(field,'function_handle'),raw=field(reshape(X,d,[]),args{:});else,raw=field;end
assert(isnumeric(raw)&&~isempty(raw)&&all(isfinite(raw(:))),'mdemat:fem:InvalidField','Canonical field/jet data must be finite numeric values.');
if ~isa(field,'function_handle')
    assert(mod(numel(raw),n)==0,'mdemat:fem:InvalidFieldShape','A constant field/jet has invalid component axes.');
    raw=repmat(reshape(raw,n,1,[]),1,nq,1);
elseif ismatrix(raw)
    if isscalar(raw)&&n==1,raw=repmat(raw,1,nq);
    elseif size(raw,1)==n&&size(raw,2)==1,raw=repmat(raw,1,nq);
    elseif size(raw,1)==n&&size(raw,2)==nq
        % Components-first is authoritative, including square matrices.
    elseif size(raw,2)==nq&&mod(size(raw,1),n)==0
        nf=size(raw,1)/n;raw=permute(reshape(raw,n,nf,nq),[1,3,2]);
    elseif size(raw,1)==nq&&mod(size(raw,2),n)==0
        raw=reshape(raw,nq,n,[]);raw=permute(raw,[2,1,3]);
    elseif isvector(raw)&&n==1&&mod(numel(raw),nq)==0
        raw=reshape(raw,1,nq,[]);
    else,error('mdemat:fem:InvalidFieldShape','Canonical interpolation requires component/jet axes followed by points and fields.');end
end
assert(mod(numel(raw),n*nq)==0,'mdemat:fem:InvalidFieldShape','Canonical field/jet data lost its point axis.');
values=reshape(raw,[shape,nq,1,numel(raw)/(n*nq)]);
end
