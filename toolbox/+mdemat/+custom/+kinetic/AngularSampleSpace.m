classdef AngularSampleSpace < handle
    %ANGULARSAMPLESPACE Native-node angular samples with explicit dual moments.
    % The RBF extension uses its declared Euclidean chart. Native cardinality
    % does not establish spectral convergence or accuracy between nodes.
    properties (SetAccess=private)
        Basis
        Domain
        Measure
        RepresentationType = 'nodal'
        DimReduction
    end
    properties
        Mass = []
        Design = []
    end
    properties (Access=private)
        OwnedProjection
        AutoMass = false
        AutoDesign = false
        CoefficientRunning (1,1) logical = false
        MassFactor = []
        DesignFactor = []
    end
    properties (Dependent,SetAccess=private)
        Projection % Detached sample workspace; native axes and Rule are retained.
        NDofs
        NDims
        NPoints
    end
    methods
        function obj=AngularSampleSpace(basis,domain,projection,reduction,options)
            arguments
                basis (1,1) mdemat.data.function.Function
                domain (1,1) mdemat.data.geometry.Geometry
                projection (1,1) mdemat.common.integrate.Integrator
                reduction {mustBeTextScalar}
                options.mass = "auto"
                options.design = "auto"
            end
            obj.Basis=basis;obj.Domain=domain;obj.Measure=struct('Kind','native-angular-quadrature');
            projection=projection.copy();projection.setValues(basis);obj.DimReduction=char(reduction);
            autoMass=isequal(options.mass,"auto");autoDesign=isequal(options.design,"auto");
            mass=options.mass;if autoMass,mass=mdemat.common.integrate.weightedGram(projection.Values,projection.Weights);end
            design=options.design;if autoDesign,design=projection.Values.';end
            obj.validateOperator(mass,true);obj.validateOperator(design,false);
            obj.OwnedProjection=projection;obj.Mass=mass;obj.Design=design;
            obj.AutoMass=autoMass;obj.AutoDesign=autoDesign;
        end
        function n=get.NDofs(obj),n=obj.Basis.NCodims;end
        function n=get.NDims(obj),n=obj.Basis.NDims;end
        function n=get.NPoints(obj),n=obj.OwnedProjection.NPoints;end
        function value=get.Projection(obj),value=obj.OwnedProjection.copy();end
        function policy=coefficientPolicy(obj),policy=struct('AutoMass',obj.AutoMass,'AutoDesign',obj.AutoDesign);end
        function setProjection(obj,projection)
            arguments
                obj
                projection (1,1) mdemat.common.integrate.Integrator
            end
            obj.assertCoefficientIdle();obj.CoefficientRunning=true;
            guard=onCleanup(@()obj.endCoefficientOperation());
            candidate=projection.copy();candidate.setValues(obj.Basis);
            mass=obj.Mass;if obj.AutoMass,mass=mdemat.common.integrate.weightedGram(candidate.Values,candidate.Weights);end
            design=obj.Design;if obj.AutoDesign,design=candidate.Values.';end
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
        function coefficients=solveMoments(obj,moments),coefficients=obj.solveCoefficientSystem("mass",moments);end
        function coefficients=interpolateSamples(obj,samples)
            if size(obj.Design,1)~=obj.NDofs,error('mdemat:kinetic:InterpolationDesign','Interpolation requires a square evaluation design.');end
            coefficients=obj.solveCoefficientSystem("design",samples);
        end
        function coefficients=fitSamples(obj,samples),coefficients=obj.solveCoefficientSystem("design",samples);end
    end
    methods (Access=protected)
        function factor=factorCoefficientSystem(~,matrix)
            factor=mdemat.common.linalg.factorLeastSquares(matrix);
        end
        function coefficients=applyCoefficientFactor(~,factor,values)
            coefficients=mdemat.common.linalg.solveLeastSquaresFactor(factor,values);
        end
    end
    methods (Access=private)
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
            if isempty(matrix),error('mdemat:kinetic:EmptyCoefficientSystem','Set the declared coefficient operator before solving.');end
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
                error('mdemat:kinetic:CoefficientResult','The actual coefficient stage must return finite modes-by-fields values.');
            end
            % Publish only after both actual stages and the result are valid.
            if kind=="mass",obj.MassFactor=factor;else,obj.DesignFactor=factor;end
        end
        function assertCoefficientIdle(obj)
            if obj.CoefficientRunning,error('mdemat:kinetic:CoefficientBusy','An active coefficient operation cannot reenter or replace its operators.');end
        end
        function endCoefficientOperation(obj),obj.CoefficientRunning=false;end
        function validateOperator(obj,value,square)
            if isnumeric(value)&&isempty(value),return;end
            if ~isnumeric(value)||~isfloat(value)||~ismatrix(value)||any(~isfinite(value),'all')|| ...
                    size(value,2)~=obj.NDofs||(square&&size(value,1)~=obj.NDofs)
                error('mdemat:kinetic:CoefficientOperator','Coefficient operators require finite entries and one column per mode; Mass is square.');
            end
        end
        function validateCoefficients(obj,values)
            if size(values,1)~=obj.NDofs||any(~isfinite(values),'all')
                error('mdemat:kinetic:CoefficientShape','Supply finite modes-by-fields coefficients.');
            end
        end
    end
end
