classdef SpectralSpace < handle
    %SPECTRALSPACE Global basis expansion with explicit measure and Gram solve.
    % Synthesis uses C.'*Basis(X). Moments and samples are distinct inputs.
    % The space owns reusable QR factors; no generic approximation hierarchy.
    properties (SetAccess=private)
        Basis
        Domain
        Measure
        RepresentationType = 'modal'
        DimReduction = ''
    end
    properties
        Mass = []
        Design = []
    end
    properties (Access=private)
        OwnedProjection = []
        AutoMass = false
        AutoDesign = false
        CoefficientRunning (1,1) logical = false
        MassFactor = []
        DesignFactor = []
    end
    properties (Dependent,SetAccess=private)
        Projection % Independent sample view; mutation never changes the owned functional.
        NDofs
        NDims
        NPoints
    end
    methods
        function obj=SpectralSpace(basis,domain,measure,projection,options)
            arguments
                basis (1,1) mdemat.data.function.Function
                domain
                measure
                projection
                options.mass = "auto"
                options.design = "auto"
                options.representation {mustBeTextScalar} = 'modal'
                options.reduction {mustBeTextScalar} = ''
            end
            obj.Basis=basis;obj.Domain=domain;obj.Measure=measure;
            if ~ismember(string(options.representation),["linear","modal","nodal"])
                error('mdemat:spm:Representation','Unknown spectral coordinate representation.');
            end
            obj.RepresentationType=char(options.representation);
            obj.DimReduction=char(options.reduction);
            candidate=obj.prepareProjection(projection);
            autoMass=isequal(options.mass,"auto");autoDesign=isequal(options.design,"auto");
            mass=options.mass;if autoMass,mass=obj.projectionGram(candidate);end
            design=options.design;
            if autoDesign,design=[];if strcmp(obj.RepresentationType,'modal'),design=mass;end;end
            obj.validateOperator(mass,true);obj.validateOperator(design,false);
            obj.OwnedProjection=candidate;obj.Mass=mass;obj.Design=design;
            obj.AutoMass=autoMass;obj.AutoDesign=autoDesign;
        end
        function n=get.NDofs(obj),n=obj.Basis.NCodims;end
        function n=get.NDims(obj),n=obj.Basis.NDims;end
        function n=get.NPoints(obj),n=0;if ~isempty(obj.OwnedProjection),n=obj.OwnedProjection.NPoints;end;end
        function value=get.Projection(obj)
            value=[];if ~isempty(obj.OwnedProjection),value=obj.OwnedProjection.copy();end
        end
        function setProjection(obj,projection)
            %SETPROJECTION Prepare all dependent values before committing.
            % Explicit Mass/Design remain independent; auto operators follow
            % the new quadrature. Returned views never alias this workspace.
            obj.assertCoefficientIdle();obj.CoefficientRunning=true;
            guard=onCleanup(@()obj.endCoefficientOperation());
            candidate=obj.prepareProjection(projection);
            mass=obj.Mass;if obj.AutoMass,mass=obj.projectionGram(candidate);end
            design=obj.Design;
            if obj.AutoDesign,design=[];if strcmp(obj.RepresentationType,'modal'),design=mass;end;end
            obj.validateOperator(mass,true);obj.validateOperator(design,false);
            autoMass=obj.AutoMass;autoDesign=obj.AutoDesign;
            clear guard
            obj.OwnedProjection=candidate;obj.Mass=mass;obj.Design=design;
            obj.AutoMass=autoMass;obj.AutoDesign=autoDesign;
        end
        function set.Mass(obj,value)
            obj.assertCoefficientIdle();
            obj.validateOperator(value,true);
            obj.Mass=value;obj.AutoMass=false; %#ok<MCSUP> Explicit assignment changes the automatic policy.
            if obj.AutoDesign&&strcmp(obj.RepresentationType,'modal') %#ok<MCSUP> Preserve the declared modal dependency.
                obj.Design=value;obj.AutoDesign=true; %#ok<MCSUP> The dependent matrix and its policy change together.
            end
            obj.MassFactor=[]; %#ok<MCSUP> Invalidate the factor when its matrix changes.
        end
        function set.Design(obj,value)
            obj.assertCoefficientIdle();
            obj.validateOperator(value,false);
            obj.Design=value;obj.AutoDesign=false; %#ok<MCSUP> Explicit assignment changes the automatic policy.
            obj.DesignFactor=[]; %#ok<MCSUP> Invalidate the factor when its matrix changes.
        end
        function values=eval(obj,points,coefficients)
            obj.validateCoefficients(coefficients);
            values=reshape(coefficients,obj.NDofs,[]).'*obj.Basis.eval(reshape(points,size(points,1),[]));
        end
        function values=diff(obj,points,coefficients,multiIndex)
            obj.validateCoefficients(coefficients);
            values=reshape(coefficients,obj.NDofs,[]).'*obj.Basis.diff(reshape(points,size(points,1),[]),multiIndex);
        end
        function coefficients=solveMoments(obj,moments)
            coefficients=obj.solveCoefficientSystem("mass",moments);
        end
        function coefficients=solveFunctionals(obj,values)
            coefficients=obj.solveCoefficientSystem("design",values);
        end
        function coefficients=fitSamples(obj,samples)
            %FITSAMPLES Recover nodal coefficients; tall designs use QR LS.
            % Samples are not modal moments. A square full-rank design gives
            % interpolation; a tall design keeps its unweighted LS objective.
            if ~strcmp(obj.RepresentationType,'nodal')
                error('mdemat:spm:SampleFunctionals','Sample fitting requires a declared nodal evaluation design.');
            end
            coefficients=obj.solveCoefficientSystem("design",samples);
        end
        function [derivative,targetSpace]=differentiateCoefficients(obj,coefficients,multiIndex)
            %DIFFERENTIATECOEFFICIENTS Use this actual method and its target space.
            arguments
                obj
                coefficients {mustBeNumeric,mustBeFinite}
                multiIndex (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative}
            end
            obj.validateCoefficients(coefficients);
            if numel(multiIndex)~=obj.NDims
                error('mdemat:spm:UnsupportedDerivative','Specify one derivative order per coordinate.');
            end
            if all(multiIndex==0),derivative=coefficients;targetSpace=obj;return;end
            [matrix,targetBasis]=obj.coefficientDerivative(multiIndex);
            if ~isa(targetBasis,'mdemat.data.function.Function')||~isscalar(targetBasis)|| ...
                    targetBasis.NDims~=obj.NDims||~isfloat(matrix)|| ...
                    ~isequal(size(matrix),[targetBasis.NCodims,obj.NDofs])|| ...
                    any(~isfinite(nonzeros(matrix)))
                error('mdemat:spm:DerivativeStage','The coefficient map and target basis have incompatible finite axes.');
            end
            targetSpace=obj.createDerivativeSpace(targetBasis);
            if ~isa(targetSpace,'mdemat.common.spm.SpectralSpace')||~isscalar(targetSpace)|| ...
                    targetSpace.NDims~=obj.NDims||targetSpace.NDofs~=targetBasis.NCodims
                error('mdemat:spm:DerivativeTarget','The actual target space must match the declared derivative basis.');
            end
            shape=size(coefficients);
            derivative=matrix*reshape(coefficients,obj.NDofs,[]);
            if any(~isfinite(derivative),'all'),error('mdemat:spm:DerivativeRange','Coefficient derivatives exceed the numeric range.');end
            derivative=reshape(derivative,[targetBasis.NCodims,shape(2:end)]);
        end
        function identity=algorithmIdentity(obj)
            version=obj.algorithmVersion();
            validateattributes(version,{'double'},{'real','finite','scalar','integer','positive'});
            identity=struct('Class',class(obj),'AlgorithmVersion',version, ...
                'Configuration',obj.coefficientParameters());
        end
        function value=copy(obj)
            value=obj.createCopy();
            if ~strcmp(class(value),class(obj))||value==obj||~isequaln(value.algorithmIdentity(),obj.algorithmIdentity())
                error('mdemat:spm:InvalidCopy','Copies retain concrete type and coefficient-method configuration.');
            end
            value.OwnedProjection=[];
            if ~isempty(obj.OwnedProjection),value.OwnedProjection=obj.OwnedProjection.copy();end
            value.Mass=obj.Mass;value.Design=obj.Design;
            value.AutoMass=obj.AutoMass;value.AutoDesign=obj.AutoDesign;
        end
        function policy=coefficientPolicy(obj)
            policy=struct('AutoMass',obj.AutoMass,'AutoDesign',obj.AutoDesign);
        end
        function coefficients=projectSamples(obj,samples)
            arguments
                obj
                samples {mustBeNumeric,mustBeFinite}
            end
            coefficients=obj.solveMoments(obj.sampleMoments(samples));
        end
    end
    methods (Hidden)
        function restoreNumericalState(obj,projection,mass,design,policy)
            obj.assertCoefficientIdle();obj.CoefficientRunning=true;
            guard=onCleanup(@()obj.endCoefficientOperation());
            % Owner codec seam. Validate all numerical dependents before commit.
            if ~isstruct(policy)||~isscalar(policy)|| ...
                    ~isequal(sort(fieldnames(policy)),{'AutoDesign';'AutoMass'})|| ...
                    ~islogical(policy.AutoMass)||~isscalar(policy.AutoMass)|| ...
                    ~islogical(policy.AutoDesign)||~isscalar(policy.AutoDesign)
                error('mdemat:persistence:InvalidDescriptor','Automatic operator policies require two scalar logical fields.');
            end
            candidate=obj.prepareProjection(projection);
            obj.validateOperator(mass,true);obj.validateOperator(design,false);
            if policy.AutoMass&&~isequaln(mass,obj.projectionGram(candidate))
                error('mdemat:persistence:InvalidDescriptor','Automatic mass disagrees with projection.');
            end
            if policy.AutoDesign
                expected=[];if strcmp(obj.RepresentationType,'modal'),expected=mass;end
                if ~isequaln(design,expected),error('mdemat:persistence:InvalidDescriptor','Automatic design disagrees with its definition.');end
            end
            clear guard
            obj.OwnedProjection=candidate;obj.Mass=mass;obj.Design=design;
            obj.AutoMass=policy.AutoMass;obj.AutoDesign=policy.AutoDesign;
        end
    end
    methods (Access=protected)
        function version=algorithmVersion(~),version=1;end
        function parameters=coefficientParameters(~),parameters=struct();end
        function value=createCopy(obj)
            if ~strcmp(class(obj),'mdemat.common.spm.SpectralSpace') %#ok<STISA> A derived method supplies its trusted constructor.
                error('mdemat:spm:CopyOverrideRequired','A derived spectral method implements createCopy for its trusted constructor.');
            end
            value=mdemat.common.spm.SpectralSpace(obj.Basis,obj.Domain,obj.Measure,[], ...
                mass=obj.Mass,design=obj.Design,representation=obj.RepresentationType,reduction=obj.DimReduction);
        end
        function [matrix,targetBasis]=coefficientDerivative(obj,multiIndex)
            % Actual spectral methods may provide their own certified map.
            [matrix,targetBasis]=mdemat.common.spm.derivativeMatrix(obj.Basis,multiIndex);
        end
        function target=createDerivativeSpace(obj,targetBasis)
            if targetBasis==obj.Basis
                target=obj;
            elseif strcmp(class(obj),'mdemat.common.spm.SpectralSpace')&& ...
                    strcmp(class(targetBasis),'mdemat.data.function.MaxwellHermiteBasis')
                target=mdemat.common.spm.hermiteSpace(1,targetBasis.Order,temperature=targetBasis.Temperature);
            else
                error('mdemat:spm:DerivativeTargetOverride', ...
                    'A derived method constructs its actual changed derivative space in createDerivativeSpace.');
            end
        end
        function factor=factorCoefficientSystem(~,matrix)
            factor=mdemat.common.linalg.factorLeastSquares(matrix);
        end
        function values=applyCoefficientFactor(~,factor,right)
            values=mdemat.common.linalg.solveLeastSquaresFactor(factor,right);
        end
        function moments=sampleMoments(obj,samples)
            % Ordinary physical samples; Hermite ratios have their own API.
            projection=obj.OwnedProjection;
            if isempty(projection),error('mdemat:spm:MissingProjection','Sample projection needs an explicit integration rule.');end
            count=projection.NPoints;
            if isvector(samples)&&numel(samples)==count,samples=samples(:);end
            if size(samples,1)~=count,error('mdemat:spm:SampleShape','Samples require one row per declared integration node.');end
            moments=mdemat.common.integrate.sampleToMoments(samples,projection.Values,projection.Weights);
        end
    end
    methods (Access=private)
        function candidate=prepareProjection(obj,projection)
            if isempty(projection),candidate=[];return;end
            if ~isscalar(projection)||~(isa(projection,'mdemat.common.integrate.Integrator')||isa(projection,'mdemat.common.spm.HermiteProjection'))
                error('mdemat:spm:Projection','Use one quadrature sample workspace or a fused Hermite projection.');
            end
            candidate=projection.copy();candidate=candidate.setValues(obj.Basis);
        end
        function matrix=projectionGram(~,projection)
            if isempty(projection)
                matrix=[];
            elseif isa(projection,'mdemat.common.spm.HermiteProjection')
                matrix=projection.gram();
            else
                matrix=mdemat.common.integrate.weightedGram(projection.Values,projection.Weights);
            end
        end
        function coefficients=solveCoefficientSystem(obj,kind,values)
            obj.assertCoefficientIdle();
            obj.CoefficientRunning=true;guard=onCleanup(@()obj.endCoefficientOperation()); %#ok<NASGU>
            if kind=="mass"
                matrix=obj.Mass;factor=obj.MassFactor;
                other=obj.Design;otherFactor=obj.DesignFactor;
            else
                matrix=obj.Design;factor=obj.DesignFactor;
                other=obj.Mass;otherFactor=obj.MassFactor;
            end
            if isempty(matrix),error('mdemat:spm:EmptyCoefficientSystem','Set the declared coefficient operator before solving.');end
            if isempty(factor)
                if ~isempty(otherFactor)&&strcmp(class(matrix),class(other))&&issparse(matrix)==issparse(other)&&isreal(matrix)==isreal(other)&&isequal(matrix,other)
                    factor=otherFactor;
                else
                    factor=obj.factorCoefficientSystem(matrix);
                end
            end
            coefficients=obj.applyCoefficientFactor(factor,values);
            shape=size(values);
            if ~isfloat(coefficients)||~isequal(size(coefficients),[obj.NDofs,shape(2:end)])|| ...
                    any(~isfinite(coefficients),'all')
                error('mdemat:spm:CoefficientResult','The actual coefficient stage must return finite modes-by-fields values.');
            end
            % Publish only after both actual stages and the result are valid.
            if kind=="mass",obj.MassFactor=factor;else,obj.DesignFactor=factor;end
        end
        function assertCoefficientIdle(obj)
            if obj.CoefficientRunning,error('mdemat:spm:CoefficientBusy','An active coefficient operation cannot reenter or replace its operators.');end
        end
        function endCoefficientOperation(obj),obj.CoefficientRunning=false;end
        function validateOperator(obj,value,square)
            if isnumeric(value)&&isempty(value),return;end
            if ~isnumeric(value)||~isfloat(value)||~ismatrix(value)||any(~isfinite(value),'all')|| ...
                    size(value,2)~=obj.NDofs||(square&&size(value,1)~=obj.NDofs)
                error('mdemat:spm:CoefficientOperator','Coefficient operators require finite entries and one column per mode; Mass is square.');
            end
        end
        function validateCoefficients(obj,values)
            if size(values,1)~=obj.NDofs||any(~isfinite(values),'all')
                error('mdemat:spm:CoefficientShape','Supply finite modes-by-fields coefficients.');
            end
        end
    end
end
