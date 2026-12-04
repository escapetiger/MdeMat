classdef Element < handle
    %ELEMENT Local reference-domain expansion for finite element algorithms.
    %   Geometry defines the reference domain and Basis defines the
    %   basis/Gram/design. Global spectral representations are independent
    %   common.spm.SpectralSpace objects, without this FEM container.
    %
    %   See also mdemat.data.geometry.Geometry,
    %   mdemat.data.function.Function.

    properties (SetAccess = private)
        Geometry % Geometry object
        Basis % Explicit scalar expansion basis, absent for canonical recipes
        RepresentationType = 'modal' % Coordinate metadata, not a fitting algorithm
        Recipe = struct([]) % Fixed numeric construction recipe for native FE families
    end

    properties (Dependent, SetAccess=private)
        Volume % Detached same-type view of the owned volume quadrature
        Flux % Detached same-type views of owned face quadratures
    end
    properties
        Mass = [] % Reference Gram operator; solveMoments consumes dual moments
        Design = [] % Explicit coefficient functionals, square or tall
    end
    properties (Access=private)
        MassFactor = []
        DesignFactor = []
        CoefficientIdentity = []
        CoefficientRunning = false
        QuadratureIdentity = []
        VolumeValue = []
        FluxValue = []
        TransformIdentity = []
        TransformKeys = {}
        TransformValues = {}
        TransformReports = {}
        ReferenceIdentity = []
        ReferencePoints = []
        ReferenceOrder = []
        ReferenceTables = {}
    end
    properties (Dependent)
        NDims % Number of spatial dimensions (integer)
        NDofs % Number of degrees of freedom (integer)
        Family
        CellType
        Degree
        DegreeConvention
        Conformity
        ValueShape
        EmbeddedSubdegree
        EmbeddedSuperdegree
        MappingKind
        DualVariant
        NFluxes
    end

    methods
        function obj = Element(geometry, basis, volume, flux, options)
            % ELEMENT Constructor for Element.
            %
            %   obj = Element(geometry, basis, ..., mass=M, design=D) creates an element
            %   with an explicit basis and coefficient functionals.

            arguments
                geometry
                basis = []
                volume = []
                flux = []
                options.representation {mustBeTextScalar} = 'modal'
                options.mass = []
                options.design = []
            end

            if nargin==1 && isstruct(geometry)
                recipe=geometry;
                required={'Family','CellType','Degree','Conformity','ValueShape', ...
                    'ReferenceVertices','Entities','Exponents','Coefficients','Dofs','NDofs'};
                assert(isscalar(recipe)&&all(isfield(recipe,required)), ...
                    'mdemat:fem:ElementRecipe','Supply a complete scalar finite-element recipe.');
                assert(isscalar(recipe.NDofs)&&recipe.NDofs>=1&&recipe.NDofs==fix(recipe.NDofs)&& ...
                    numel(recipe.Dofs)==recipe.NDofs&&all(isfinite(recipe.Coefficients),'all'), ...
                    'mdemat:fem:ElementRecipe','Recipe dimensions and numeric coefficients must be valid.');
                obj.Recipe=recipe;
                vertices=recipe.ReferenceVertices;
                if size(vertices,2)==size(vertices,1)+1 && size(vertices,1)>1
                    obj.Geometry=mdemat.data.geometry.Simplex(vertices);
                else
                    box=reshape([min(vertices,[],2),max(vertices,[],2)].',[],1);
                    obj.Geometry=mdemat.data.geometry.Orthotope(box);
                end
                return
            end
            assert(isa(geometry,'mdemat.data.geometry.Geometry')&& ...
                isa(basis,'mdemat.data.function.Function'), ...
                'mdemat:fem:ElementInput','Supply a recipe or an explicit reference basis.');
            assert(ismember(string(options.representation),["linear","modal","nodal"]), ...
                'mdemat:fem:Representation','Unknown reference expansion coordinate representation.');
            obj.Geometry=geometry; obj.Basis=basis;
            obj.RepresentationType=char(options.representation);
            obj.Mass=options.mass; obj.Design=options.design;
            if ~isempty(volume)
                obj.VolumeValue=volume.copy();obj.VolumeValue.setValues(basis);
            end
            if ~isempty(flux)
                assert(~isempty(obj.VolumeValue),'mdemat:fem:VolumeRequired','Face expansions need an owned volume rule.');
                obj.VolumeValue.setPartials(basis,1);obj.FluxValue=copyIntegrators(flux);
                for k=1:numel(flux),obj.FluxValue(k).setValues(basis);end
            end
        end

        function n = get.NDims(obj)
            % GET.NDIMS Get the number of spatial dimensions.

            n = obj.Geometry.NDims;
        end

        function n = get.NDofs(obj)
            % GET.NDOFS Get the number of degrees of freedom.

            if isempty(obj.Recipe),n=obj.Basis.NCodims;else,n=obj.Recipe.NDofs;end
        end

        function value=get.Family(obj),value=obj.metadata('Family',"Expansion");end
        function value=get.CellType(obj)
            value=obj.metadata('CellType',"");
            if strlength(value)==0
                if obj.NDims==1
                    value="interval";
                elseif isa(obj.Geometry,'mdemat.data.geometry.Simplex')
                    types=["interval","triangle","tetrahedron"];
                    value=types(obj.NDims);
                elseif isa(obj.Geometry,'mdemat.data.geometry.Orthotope')
                    if obj.NDims>3
                        value="orthotope";
                    else
                        types=["interval","quadrilateral","hexahedron"];
                        value=types(obj.NDims);
                    end
                else
                    value="custom";
                end
            end
        end
        function value=get.Degree(obj)
            if ~isempty(obj.Recipe),value=obj.Recipe.Degree;return;end
            basis=obj.Basis;
            if isprop(basis,'NFactorCodims'),value=max(basis.NFactorCodims)-1;
            else,value=max(0,obj.NDofs-1);end
        end
        function value=get.DegreeConvention(obj),value=obj.metadata('DegreeConvention',"legacyExpansion");end
        function value=get.Conformity(obj),value=obj.metadata('Conformity',"L2");end
        function value=get.ValueShape(obj),value=obj.metadata('ValueShape',1);end
        function value=get.EmbeddedSubdegree(obj),value=obj.metadata('EmbeddedSubdegree',obj.Degree);end
        function value=get.EmbeddedSuperdegree(obj),value=obj.metadata('EmbeddedSuperdegree',obj.Degree);end
        function value=get.MappingKind(obj),value=obj.metadata('MappingKind',"identity");end
        function value=get.DualVariant(obj),value=obj.metadata('DualVariant',"legacy");end
        function value=get.NFluxes(obj),value=numel(obj.Flux);end

        function Y = eval(obj, X, C)
            % EVAL Evaluate a function over the element.
            %
            %   Y = eval(obj, X, C) evaluates the finite element
            %   function defined by coefficients @a C at the evaluation
            %   points @a X.

            arguments
                obj mdemat.common.fem.Element
                X {mustBeNumeric, mustBeNonempty}
                C {mustBeNumeric, mustBeNonempty}
            end

            if isempty(obj.Recipe)
                obj.validateCoefficients(C);
                points=reshape(X,size(X,1),[]);v=obj.referenceCandidates(points,0);
                if size(v,1)~=obj.NDofs||numel(v)~=obj.NDofs*size(points,2)||~allfinite(v)
                    error('mdemat:fem:CandidateShape','Reference values have invalid axes or entries.');
                end
                Y=reshape(C,obj.NDofs,[]).'*reshape(v,obj.NDofs,[]);
            else
                table=mdemat.common.fem.tabulateElement(obj,X,derivativeOrder=0);
                values=reshape(table.Values,obj.NDofs,[]);
                samples=reshape(C.'*values,size(C,2),obj.ValueShape,size(X,2));
                Y=reshape(permute(samples,[2,1,3]),obj.ValueShape*size(C,2),size(X,2));
            end
        end
        
        function Y = diff(obj, X, C, order)
            % DIFF Differentiate a function over the element.
            %
            %   Y = diff(obj, X, C, order) differentiates the
            %   finite element function defined by coefficients @a C at the
            %   evaluation points @a X with derivative @a order.
            
            arguments
                obj mdemat.common.fem.Element
                X {mustBeNumeric, mustBeNonempty}
                C {mustBeNumeric, mustBeNonempty}
                order (1, :) {mustBeNumeric,mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative,mustBeNonempty}
            end
            
            if isempty(obj.Recipe)
                obj.validateCoefficients(C);
                points=reshape(X,size(X,1),[]);total=sum(order);
                if numel(order)~=obj.NDims,error('mdemat:fem:DerivativeOrder','One order is required per reference axis.');end
                if total>2
                    values=obj.referenceDerivative(points,order);
                elseif total==0
                    [values,~,~]=obj.referenceTable(points,0);
                elseif total==1
                    [~,G,~]=obj.referenceTable(points,1);values=G(:,:,find(order),:);
                else
                    [~,~,H]=obj.referenceTable(points,2);axes=repelem(1:obj.NDims,order);values=H(:,:,axes(1),axes(2),:);
                end
                Y=reshape(C,obj.NDofs,[]).'*reshape(values,obj.NDofs,[]);
            else
                total=sum(order);
                assert(numel(order)==obj.NDims&&total<=2, ...
                    'mdemat:fem:DerivativeOrder','Reference recipe derivatives support orders zero through two.');
                if total==0,Y=obj.eval(X,C);return;end
                table=mdemat.common.fem.tabulateElement(obj,X,derivativeOrder=total);
                if total==1
                    values=table.Gradients(:,:,find(order),:);
                else
                    assert(obj.ValueShape==1,'mdemat:fem:ValueShape','Second derivatives require a scalar recipe.');
                    axes=repelem(1:obj.NDims,order);values=table.Hessians(:,axes(1),axes(2),:);
                end
                samples=reshape(C.'*reshape(values,obj.NDofs,[]),size(C,2),obj.ValueShape,size(X,2));
                Y=reshape(permute(samples,[2,1,3]),obj.ValueShape*size(C,2),size(X,2));
            end
        end

        function Y = solveFunctionals(obj, F)
            % SOLVEFUNCTIONALS Solve the declared coefficient equations.
            %
            %   U = fit(obj, F) fits data over the element by
            %   solving the fitting system \f$D*U = F\f$, where \f$D\f$ is
            %   the design matrix. Handles well-posed and overdetermined
            %   systems using least squares when necessary.
            
            arguments
                obj mdemat.common.fem.Element
                F {mustBeNumeric, mustBeNonempty}
            end

            assert(isempty(obj.Recipe),'mdemat:fem:ReferenceFit', ...
                'Recipe interpolation needs a declared field or analytic jet; use interpolateField.');
            Y=obj.solveCoefficientSystem("design",F);
        end

        function Y = solveMoments(obj, F)
            % SOLVEMOMENTS Solve the reference mass pairing against dual moments.
            %
            %   U = project(obj, F) solves Mass*U=F for basis moments F.
            %   Physical point samples must first be embedded using their
            %   declared quadrature. For high-order physical Hermite data,
            %   Volume.projectRatio accepts an explicitly supplied F/M_T.
            
            arguments
                obj mdemat.common.fem.Element
                F {mustBeNumeric, mustBeNonempty}
            end

            if isempty(obj.Recipe)
                Y=obj.solveCoefficientSystem("mass",F);
            else
                [x,w]=mdemat.common.fem.referenceRule(obj.CellType,2*obj.EmbeddedSuperdegree+2);
                table=mdemat.common.fem.tabulateElement(obj,x,derivativeOrder=0);
                mass=zeros(obj.NDofs);
                for q=1:numel(w)
                    values=reshape(table.Values(:,:,q),obj.NDofs,obj.ValueShape);
                    mass=mass+conj(values)*values.'*w(q);
                end
                Y=mass\F;
            end
        end
    end

    methods
        function set.Mass(obj,value)
            if obj.CoefficientRunning,error('mdemat:fem:RunInProgress','Coefficient operators are frozen during a solve.');end
            obj.validateOperator(value,true);
            obj.Mass=value;
            obj.MassFactor=[]; %#ok<MCSUP> Invalidate the factor when its matrix changes.
        end
        function set.Design(obj,value)
            if obj.CoefficientRunning,error('mdemat:fem:RunInProgress','Coefficient operators are frozen during a solve.');end
            obj.validateOperator(value,false);
            obj.Design=value;
            obj.DesignFactor=[]; %#ok<MCSUP> Invalidate the factor when its matrix changes.
        end
        function values=interpolateSamples(obj,samples)
            if ~strcmp(obj.RepresentationType,'nodal')||size(obj.Design,1)~=obj.NDofs
                error('mdemat:fem:InterpolationFunctionals','Point interpolation requires a square nodal design.');
            end
            values=obj.solveCoefficientSystem("design",samples);
        end
    end

    methods (Access=private)
        function coefficients=solveCoefficientSystem(obj,kind,values)
            if obj.CoefficientRunning,error('mdemat:fem:RunInProgress','A coefficient solve cannot recursively enter itself.');end
            identity=obj.algorithmIdentity();
            if ~isequaln(identity,obj.CoefficientIdentity)
                obj.MassFactor=[];obj.DesignFactor=[];obj.CoefficientIdentity=identity;
            end
            obj.CoefficientRunning=true;
            try
            if kind=="mass"
                matrix=obj.Mass;factor=obj.MassFactor;
                other=obj.Design;otherFactor=obj.DesignFactor;
            else
                matrix=obj.Design;factor=obj.DesignFactor;
                other=obj.Mass;otherFactor=obj.MassFactor;
            end
            if isempty(matrix),error('mdemat:fem:EmptyCoefficientSystem','Set the declared coefficient operator before solving.');end
            if isempty(factor)
                if ~isempty(otherFactor)&&strcmp(class(matrix),class(other))&&issparse(matrix)==issparse(other)&&isreal(matrix)==isreal(other)&&isequal(matrix,other)
                    factor=otherFactor;
                else
                    factor=obj.factorCoefficientSystem(matrix,kind);
                end
            end
            coefficients=obj.applyCoefficientFactor(factor,values,kind);
            shape=size(values);expected=[obj.NDofs,shape(2:end)];
            if ~isequal(size(coefficients),expected)||any(~isfinite(coefficients),'all')
                error('mdemat:fem:CoefficientShape','A coefficient stage returned invalid axes or entries.');
            end
            if ~isequaln(identity,obj.algorithmIdentity()),error('mdemat:fem:ConfigurationChanged','Element parameters changed during coefficient evaluation.');end
            if kind=="mass",obj.MassFactor=factor;else,obj.DesignFactor=factor;end
            obj.CoefficientRunning=false;
            catch failure
                obj.CoefficientRunning=false;rethrow(failure)
            end
        end
        function validateOperator(obj,value,square)
            if isnumeric(value)&&isempty(value),return;end
            if ~isnumeric(value)||~isfloat(value)||~ismatrix(value)||any(~isfinite(value),'all')|| ...
                    size(value,2)~=obj.NDofs||(square&&size(value,1)~=obj.NDofs)
                error('mdemat:fem:CoefficientOperator','Coefficient operators require finite entries and one column per mode; Mass is square.');
            end
        end
        function validateCoefficients(obj,values)
            if size(values,1)~=obj.NDofs||any(~isfinite(values),'all')
                error('mdemat:fem:CoefficientShape','Supply finite modes-by-fields coefficients.');
            end
        end
        function value=metadata(obj,name,fallback)
            if isempty(obj.Recipe),value=fallback;else,value=obj.Recipe.(name);end
        end
    end
    methods
        function value=get.Volume(obj),obj.refreshQuadratureTables();value=copyIntegrators(obj.VolumeValue);end
        function value=get.Flux(obj),obj.refreshQuadratureTables();value=copyIntegrators(obj.FluxValue);end
        function data=volumeData(obj)
            %VOLUMEDATA Native arrays of the owned rule; no mutable view escapes.
            obj.refreshQuadratureTables();data=quadratureData(obj.VolumeValue);
        end
        function data=fluxData(obj,index)
            obj.refreshQuadratureTables();data=quadratureData(obj.FluxValue(index));
        end
        function identity=algorithmIdentity(obj)
            version=obj.algorithmVersion();parameters=obj.elementParameters();
            if ~isnumeric(version)||~isscalar(version)||~isreal(version)||~isfinite(version)||version<1||version~=fix(version)|| ...
                    ~isstruct(parameters)||~isscalar(parameters)||~femPlainValues(parameters)
                error('mdemat:fem:MethodIdentity','Declare a positive method version and plain mathematical parameter record.');
            end
            identity=struct('Class',class(obj),'Version',version,'Parameters',parameters);
        end
        function moments=sampleMoments(obj,samples)
            %SAMPLEMOMENTS Hermitian reference pairing with owned quadrature.
            obj.refreshQuadratureTables();p=obj.VolumeValue;
            if isempty(p),error('mdemat:fem:VolumeRequired','Moment sampling needs a volume quadrature.');end
            if ~isfloat(samples)||size(samples,1)~=p.NPoints||any(~isfinite(samples),'all')
                error('mdemat:fem:SampleShape','Samples require point-by-field finite floating values.');
            end
            moments=(conj(p.Values).*p.Weights)*samples;
        end
    end
    methods (Sealed)
        function values=coefficientSamples(obj,samples)
            %COEFFICIENTSAMPLES Actual modal moments or nodal functionals.
            obj.refreshQuadratureTables();p=obj.VolumeValue;
            if isempty(p)||~isfloat(samples)||size(samples,1)~=p.NPoints||~allfinite(samples)
                error('mdemat:fem:SampleShape','Coefficient samples need the owned point-by-field layout.');
            end
            values=obj.sampleFunctionals(samples);
            if ~isfloat(values)||~ismatrix(values)||~allfinite(values)
                error('mdemat:fem:SampleShape','A coefficient-functional stage returned invalid values.');
            end
        end
        function values=applyDofs(obj,geometry,field,options)
            %APPLYDOFS Apply the actual physical dual, with immutable axes.
            arguments
                obj
                geometry
                field
                options.dofs (1,:) double = 1:obj.NDofs
            end
            if isempty(obj.Recipe),error('mdemat:fem:ReferenceFit','An explicit expansion uses coefficient functionals.');end
            ids=options.dofs;
            if any(~isfinite(ids)|ids~=fix(ids)|ids<1|ids>obj.NDofs),error('mdemat:fem:DofSelection','Invalid local dual selection.');end
            identity=obj.algorithmIdentity();obj.checkedCellGeometry(geometry);values=obj.evaluateDofs(geometry,field,ids);
            if ~isequaln(identity,obj.algorithmIdentity()),error('mdemat:fem:ConfigurationChanged','Element parameters changed during dual evaluation.');end
            if ~isfloat(values)||~ismatrix(values)||size(values,1)~=numel(ids)||any(~isfinite(values),'all')
                error('mdemat:fem:Interpolation','A physical dual stage returned invalid values.');
            end
        end
        function table=tabulateCell(obj,geometry,xi,order)
            %TABULATECELL Validated physical tables through the actual element.
            % The public acceptance/cache boundary cannot be replaced by a
            % specialized mathematical stage. Local DOFs stay physical duals.
            if nargin<4,order=2;end
            d=obj.NDims;
            if ~isnumeric(xi)||~isreal(xi)||size(xi,1)~=d||any(~isfinite(xi),'all')|| ...
                    ~isscalar(order)||~isfinite(order)||order~=fix(order)||order<0||order>2
                error('mdemat:fem:TabulationPoints','Reference coordinates/order are invalid.');
            end
            identity=obj.algorithmIdentity();obj.checkedCellGeometry(geometry);
            [v,g,h]=obj.candidateTabulation(geometry,xi,order);nc=size(v,1);nq=size(xi,2);nv=obj.ValueShape;
            expected=obj.NDofs;if ~isempty(obj.Recipe),expected=size(obj.Recipe.Coefficients,3);end
            if ~isfloat(v)||~isfloat(g)||~isfloat(h)||nc~=expected|| ...
                    ~isequal([size(v,1),size(v,2),size(v,3)],[nc,nv,nq])|| ...
                    ~isequal([size(g,1),size(g,2),size(g,3),size(g,4)],[nc,nv,d,nq])|| ...
                    ~isequal([size(h,1),size(h,2),size(h,3),size(h,4),size(h,5)],[nc,nv,d,d,nq])|| ...
                    numel(v)~=nc*nv*nq||numel(g)~=nc*nv*d*nq||numel(h)~=nc*nv*d*d*nq|| ...
                    any(~isfinite(v),'all')||any(~isfinite(g),'all')||any(~isfinite(h),'all')
                error('mdemat:fem:CandidateShape','Element candidates have invalid physical axes or values.');
            end
            info=[];
            if ~isempty(obj.Recipe)
                [T,info]=obj.validatedTransform(geometry);
                v=reshape(T.'*reshape(v,nc,[]),obj.NDofs,nv,nq);
                g=reshape(T.'*reshape(g,nc,[]),obj.NDofs,nv,d,nq);
                h=reshape(T.'*reshape(h,nc,[]),obj.NDofs,nv,d,d,nq);
            elseif nc~=obj.NDofs
                error('mdemat:fem:CandidateShape','An explicit expansion needs one candidate per mode.');
            end
            if any(~isfinite(v),'all')||any(~isfinite(g),'all')||any(~isfinite(h),'all')
                error('mdemat:fem:TabulationRange','A physical table is outside the floating-point range.');
            end
            if nv==1,H=reshape(h,obj.NDofs,d,d,nq);else,H=[];end
            div=[];curl=[];
            if nv==d&&d>1
                div=zeros(obj.NDofs,1,nq,'like',g);
                for a=1:d,div=div+reshape(g(:,a,a,:),obj.NDofs,1,nq);end
                if d==2
                    curl=reshape(g(:,2,1,:)-g(:,1,2,:),obj.NDofs,1,nq);
                else
                    curl=zeros(obj.NDofs,3,nq,'like',g);
                    curl(:,1,:)=reshape(g(:,3,2,:)-g(:,2,3,:),obj.NDofs,1,nq);
                    curl(:,2,:)=reshape(g(:,1,3,:)-g(:,3,1,:),obj.NDofs,1,nq);
                    curl(:,3,:)=reshape(g(:,2,1,:)-g(:,1,2,:),obj.NDofs,1,nq);
                end
            end
            if ~isequaln(identity,obj.algorithmIdentity()),error('mdemat:fem:ConfigurationChanged','Element parameters changed during tabulation.');end
            table=struct('Values',v,'Gradients',g,'Hessians',H,'Divergence',div, ...
                'Curl',curl,'ConstructionDiagnostics',info);
        end
    end
    methods (Access=protected)
        function value=algorithmVersion(~),value=1;end
        function parameters=elementParameters(~),parameters=struct();end
        function values=sampleFunctionals(obj,samples)
            if string(obj.RepresentationType)=="modal"
                values=obj.sampleMoments(samples);
            elseif string(obj.RepresentationType)=="nodal"
                values=samples;
            else
                error('mdemat:fem:UnsupportedProjector','This expansion does not declare sample functionals.');
            end
        end
        function factor=factorCoefficientSystem(~,matrix,~)
            factor=mdemat.common.linalg.factorLeastSquares(matrix);
        end
        function values=applyCoefficientFactor(~,factor,values,~)
            values=mdemat.common.linalg.solveLeastSquaresFactor(factor,values);
        end
        function validateCellGeometry(obj,geometry)
            J=geometry.Jacobian;
            if obj.Family=="BognerFoxSchmit"
                tolerance=100*eps*norm(J,inf);
                if any(sum(abs(J)>tolerance,1)~=1)||any(sum(abs(J)>tolerance,2)~=1)
                    error('mdemat:fem:GeometryCapability','Bogner-Fox-Schmit requires axis-aligned rectangles.');
                end
            end
        end
        function [v,g,h]=referenceCandidates(obj,xi,order)
            % Generic numeric-recipe/explicit-expansion import remains a
            % legitimate representation; concrete families override this stage.
            if ~isempty(obj.Recipe)
                [v,g,h]=mdemat.common.fem.polynomialTabulation(obj.Recipe.Exponents,obj.Recipe.Coefficients,xi,order);
            else
                if nargout<2,v=expansionCandidates(obj.Basis,xi,order);
                else,[v,g,h]=expansionCandidates(obj.Basis,xi,order);end
            end
        end
        function value=referenceDerivative(obj,xi,order)
            value=obj.Basis.diff(xi,order);
        end
        function M=candidateMap(obj,geometry)
            % Fixed recipe import, without constructor dispatch.
            nv=obj.ValueShape;M=eye(nv);
            if isempty(obj.Recipe),return;end
            if string(obj.Recipe.MappingKind)=="contravariantPiola"
                M=geometry.Jacobian/det(geometry.Jacobian);
            elseif string(obj.Recipe.MappingKind)=="covariantPiola"
                M=geometry.Jacobian.'\eye(obj.NDims);
            end
        end
        function [v,g,h]=candidateTabulation(obj,geometry,xi,order)
            [vr,gr,hr]=obj.referenceTable(xi,order);
            [v,g,h]=mapCandidates(vr,gr,hr,geometry.Jacobian,obj.candidateMap(geometry),order);
        end
        function [D,C]=dualSystem(obj,geometry)
            jet=struct('Value',@(xi)obj.candidateValues(geometry,xi), ...
                'Gradient',@(xi)obj.candidateGradients(geometry,xi), ...
                'Hessian',@(xi)obj.candidateHessians(geometry,xi),'ReferenceCoordinates',true);
            D=obj.evaluateDofs(geometry,jet,1:obj.NDofs);
            C=obj.constraintMatrix(geometry);
        end
        function values=evaluateDofs(obj,geometry,field,ids)
            values=mdemat.common.fem.applyElementDofs(obj.Recipe,geometry,field,dofs=ids);
        end
        function C=constraintMatrix(obj,geometry)
            nc=size(obj.Recipe.Coefficients,3);C=zeros(0,nc);
            if string(obj.Recipe.Constraints)=="bell",C=obj.bellTraceConstraints(geometry);end
        end
        function C=bellTraceConstraints(obj,geometry)
            % Shared Bell trace mathematics; concrete Bell owns its stage.
            nc=size(obj.Recipe.Coefficients,3);C=zeros(3,nc);
            for e=1:3
                entity=geometry.Entities{2}{e};[xi,w,~,s]=mdemat.common.fem.entityRule(entity,8);
                [~,G]=obj.candidateTabulation(geometry,xi,1);normal=zeros(nc,numel(w));
                for a=1:2,normal=normal+entity.Normal(a)*reshape(G(:,1,a,:),nc,numel(w));end
                C(e,:)=normal*(w.*(70*s.^4-15*s.^2+3/8)).';
            end
        end
        function [T,condition]=constructTransform(~,D,C)
            [T,condition]=solveDualTransform(D,C);
        end
        function invalidateElementCaches(obj)
            obj.MassFactor=[];obj.DesignFactor=[];obj.CoefficientIdentity=[];obj.QuadratureIdentity=[];obj.TransformIdentity=[];
            obj.TransformKeys={};obj.TransformValues={};obj.TransformReports={};
            obj.ReferenceIdentity=[];obj.ReferencePoints=[];obj.ReferenceOrder=[];obj.ReferenceTables={};
        end
    end
    methods (Access=private)
        function refreshQuadratureTables(obj)
            if isempty(obj.VolumeValue)||~isempty(obj.Recipe),return;end
            identity=obj.algorithmIdentity();
            if isequaln(identity,obj.QuadratureIdentity),return;end
            volume=obj.prepareQuadrature(obj.VolumeValue);flux=copyIntegrators(obj.FluxValue);
            for k=1:numel(flux),flux(k)=obj.prepareQuadrature(flux(k));end
            if ~isequaln(identity,obj.algorithmIdentity()),error('mdemat:fem:ConfigurationChanged','Element parameters changed while preparing quadrature tables.');end
            obj.VolumeValue=volume;obj.FluxValue=flux;obj.QuadratureIdentity=identity;
        end
        function candidate=prepareQuadrature(obj,source)
            candidate=source.copy();nodes=candidate.Nodes;np=candidate.NPoints;
            [v,~,~]=obj.referenceTable(nodes,0);candidate.Values=reshape(v,obj.NDofs,np);
            order=candidate.DerivOrder;
            if order>0
                partials=cell(1,order);
                for k=1:order
                    orders=mdemat.data.index.sumBoundedIndices(obj.NDims,obj.NDims+k,minSum=obj.NDims+k)-1;
                    values=cell(1,size(orders,1));
                    if k<=2,[~,G,H]=obj.referenceTable(nodes,k);end
                    for j=1:size(orders,1)
                        axes=repelem(1:obj.NDims,orders(j,:));
                        if k==1
                            entry=G(:,:,axes(1),:);
                        elseif k==2
                            entry=H(:,:,axes(1),axes(2),:);
                        else
                            entry=obj.referenceDerivative(nodes,orders(j,:));
                        end
                        values{j}=reshape(entry,obj.NDofs,np);
                    end
                    partials{k}=cat(3,values{:});
                end
                candidate.Partials=partials;
            end

        end
        function checkedCellGeometry(obj,geometry)
            d=obj.NDims;
            if ~isstruct(geometry)||~isscalar(geometry)||~isfield(geometry,'Jacobian')|| ...
                    ~isnumeric(geometry.Jacobian)||~isequal(size(geometry.Jacobian),[d,d])|| ...
                    ~isreal(geometry.Jacobian)||~allfinite(geometry.Jacobian)
                error('mdemat:fem:DegenerateCell','A cell needs a real finite square affine Jacobian.');
            end
            delta=det(geometry.Jacobian);
            if ~isfinite(delta)||abs(delta)<=realmin
                error('mdemat:fem:DegenerateCell','A cell needs a representable nonsingular affine Jacobian.');
            end
            obj.validateCellGeometry(geometry);
        end
        function [v,g,h]=referenceTable(obj,xi,order)
            identity=struct('Algorithm',obj.algorithmIdentity(),'Recipe',obj.Recipe);
            if isequaln(identity,obj.ReferenceIdentity)&&isequal(xi,obj.ReferencePoints)&&isequal(order,obj.ReferenceOrder)
                v=obj.ReferenceTables{1};g=obj.ReferenceTables{2};h=obj.ReferenceTables{3};return
            end
            [v,g,h]=obj.referenceCandidates(xi,order);nc=size(v,1);d=obj.NDims;nv=obj.ValueShape;nq=size(xi,2);
            expected=obj.NDofs;if ~isempty(obj.Recipe),expected=size(obj.Recipe.Coefficients,3);end
            if ~isfloat(v)||~isfloat(g)||~isfloat(h)||nc~=expected|| ...
                    ~isequal([size(v,1),size(v,2),size(v,3)],[nc,nv,nq])|| ...
                    ~isequal([size(g,1),size(g,2),size(g,3),size(g,4)],[nc,nv,d,nq])|| ...
                    ~isequal([size(h,1),size(h,2),size(h,3),size(h,4),size(h,5)],[nc,nv,d,d,nq])|| ...
                    numel(v)~=nc*nv*nq||numel(g)~=nc*nv*d*nq||numel(h)~=nc*nv*d*d*nq|| ...
                    any(~isfinite(v),'all')||any(~isfinite(g),'all')||any(~isfinite(h),'all')
                error('mdemat:fem:CandidateShape','A reference candidate stage returned invalid axes or values.');
            end
            if ~isequaln(identity,struct('Algorithm',obj.algorithmIdentity(),'Recipe',obj.Recipe))
                error('mdemat:fem:ConfigurationChanged','Reference candidate parameters changed during evaluation.');
            end
            % A single bounded immutable table, independent of cell geometry.
            if 16*(numel(v)+numel(g)+numel(h))<=8*1024^2
                obj.ReferenceIdentity=identity;obj.ReferencePoints=xi;obj.ReferenceOrder=order;obj.ReferenceTables={v,g,h};
            end
        end
        function key=transformGeometryKey(obj,geometry)
            % Only exact built-ins prove translation-independent physical duals.
            % Unknown derived stages may use origins, IDs or other geometry.
            builtin={ ...
                'mdemat.common.fem.Element', ...
                'mdemat.common.fem.element.LagrangeElement', ...
                'mdemat.common.fem.element.ModalElement', ...
                'mdemat.common.fem.element.CrouzeixRaviartElement', ...
                'mdemat.common.fem.element.HermiteElement', ...
                'mdemat.common.fem.element.BognerFoxSchmitElement', ...
                'mdemat.common.fem.element.MorleyElement', ...
                'mdemat.common.fem.element.BellElement', ...
                'mdemat.common.fem.element.ArgyrisElement', ...
                'mdemat.common.fem.element.RaviartThomasElement', ...
                'mdemat.common.fem.element.BrezziDouglasMariniElement', ...
                'mdemat.common.fem.element.NedelecFirstElement', ...
                'mdemat.common.fem.element.NedelecSecondElement'};
            if any(strcmp(class(obj),builtin)),key=elementGeometryKey(geometry);
            else,key=geometry;end
        end
        function [T,info]=validatedTransform(obj,geometry)
            identity=struct('Algorithm',obj.algorithmIdentity(),'Recipe',obj.Recipe);
            if ~isequaln(identity,obj.TransformIdentity)
                obj.TransformIdentity=identity;obj.TransformKeys={};obj.TransformValues={};obj.TransformReports={};
            end
            key=obj.transformGeometryKey(geometry);
            for k=1:numel(obj.TransformKeys)
                if isequal(key,obj.TransformKeys{k})
                    T=obj.TransformValues{k};info=obj.TransformReports{k};info.CacheHit=true;return
                end
            end
            [D,C]=obj.dualSystem(geometry);nc=size(obj.Recipe.Coefficients,3);
            if ~isfloat(D)||~isequal(size(D),[obj.NDofs,nc])||~isfloat(C)||size(C,2)~=nc|| ...
                    any(~isfinite(D),'all')||any(~isfinite(C),'all')
                error('mdemat:fem:DualDimension','A dual stage returned invalid dimensions or values.');
            end
            [T,condition]=obj.constructTransform(D,C);
            if ~isfloat(T)||~isequal(size(T),[nc,obj.NDofs])||any(~isfinite(T),'all')
                error('mdemat:fem:DualResidual','A transform stage returned invalid coefficients.');
            end
            residual=norm(D*T-eye(obj.NDofs),inf);constraintResidual=norm(C*T,inf);
            if residual>5e-8||constraintResidual>5e-8*max(1,norm(C,inf)*norm(T,inf))
                error('mdemat:fem:DualResidual','Physical dual construction failed its unscaled residual check.');
            end
            info=struct('ReciprocalCondition',condition,'DualResidual',residual, ...
                'ConstraintResidual',constraintResidual,'NCandidates',nc,'NDofs',obj.NDofs,'CacheHit',false);
            if ~isequaln(identity,struct('Algorithm',obj.algorithmIdentity(),'Recipe',obj.Recipe))
                error('mdemat:fem:ConfigurationChanged','Transform parameters changed during construction.');
            end
            if numel(obj.TransformKeys)>=64,obj.TransformKeys(1)=[];obj.TransformValues(1)=[];obj.TransformReports(1)=[];end
            obj.TransformKeys{end+1}=key;obj.TransformValues{end+1}=T;obj.TransformReports{end+1}=info;
        end
        function V=candidateValues(obj,g,xi)
            v=obj.candidateTabulation(g,xi,0);
            V=reshape(permute(v,[2,3,1]),obj.ValueShape,size(xi,2),1,size(v,1));
        end
        function G=candidateGradients(obj,g,xi)
            [~,v]=obj.candidateTabulation(g,xi,1);
            G=reshape(permute(v,[2,3,4,1]),obj.ValueShape,obj.NDims,size(xi,2),1,size(v,1));
        end
        function H=candidateHessians(obj,g,xi)
            [~,~,v]=obj.candidateTabulation(g,xi,2);
            H=reshape(permute(v,[2,3,4,5,1]),obj.ValueShape,obj.NDims,obj.NDims,size(xi,2),1,size(v,1));
        end
    end
end
function copies=copyIntegrators(values)
if isempty(values),copies=[];return;end
parts=arrayfun(@(value)value.copy(),values,UniformOutput=false);copies=reshape([parts{:}],size(values));
end
function data=quadratureData(p)
if isempty(p),data=[];return;end
data=struct('Nodes',p.Nodes,'Weights',p.Weights,'Values',p.Values,'Partials',{p.Partials}, ...
    'NPoints',p.NPoints,'NDims',p.NDims,'NCodims',p.NCodims,'DerivOrder',p.DerivOrder);
end
function [v,g,h]=expansionCandidates(basis,xi,order)
d=size(xi,1);nq=size(xi,2);nl=basis.NCodims;v=reshape(full(basis.eval(xi)),nl,1,nq);
if nargout<2,return;end
g=zeros(nl,1,d,nq,'like',v);h=zeros(nl,1,d,d,nq,'like',v);
for a=1:d
    derivative=zeros(1,d);derivative(a)=1;
    if order>=1,g(:,1,a,:)=reshape(basis.diff(xi,derivative),nl,1,1,nq);end
    if order>=2
        for b=1:d
            second=derivative;second(b)=second(b)+1;
            h(:,1,a,b,:)=reshape(basis.diff(xi,second),nl,1,1,1,nq);
        end
    end
end
end
function [values,gradients,hessians]=mapCandidates(vr,gr,hr,J,M,order)
d=size(J,1);nv=size(vr,2);nc=size(vr,1);nq=size(vr,3);B=J\eye(d);
if ~isequal(size(M),[nv,nv])||any(~isfinite(M),'all'),error('mdemat:fem:ValueShape','Invalid candidate value map.');end
values=zeros(nc,nv,nq,'like',vr);gradients=zeros(nc,nv,d,nq,'like',vr);hessians=zeros(nc,nv,d,d,nq,'like',vr);
for a=1:nv
 for i=1:nv
  values(:,a,:)=values(:,a,:)+M(a,i)*vr(:,i,:);
  if order<1,continue;end
  for b=1:d
   for j=1:d
    gradients(:,a,b,:)=gradients(:,a,b,:)+M(a,i)*B(j,b)*gr(:,i,j,:);
    if order<2,continue;end
    for c=1:d
     for k=1:d,hessians(:,a,b,c,:)=hessians(:,a,b,c,:)+M(a,i)*B(j,b)*B(k,c)*hr(:,i,j,k,:);end
    end
   end
  end
 end
end
end
