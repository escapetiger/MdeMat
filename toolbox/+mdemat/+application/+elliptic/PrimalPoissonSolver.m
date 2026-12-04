classdef (Abstract) PrimalPoissonSolver < handle
    %PRIMALPOISSONSOLVER Scalar gradient-form -div(A grad u)+c*u=f.
    %   Concrete conforming/nonconforming methods share constraints, exact
    %   componentwise compatibility and accepted-result/cache ownership.
    properties (SetAccess=private)
        Space
        Conformity
        Solution = struct()
        Report = struct()
        Status = "UNPREPARED"
    end
    properties (GetAccess=protected,SetAccess=private)
        Coefficient
        Reaction
        Drift
        RobinCoefficient
        Boundary = struct('Dirichlet',[],'Neumann',[],'Robin',[])
        QuadratureDegree
        Tolerance
    end
    properties (Access=private)
        Matrix = []
        LinearMethod = []
        ProvidedLinearMethod = []
        PreparedSpatialIdentity = []
        Running = false
    end
    methods
        function obj=PrimalPoissonSolver(space,conformity,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                conformity (1,1) string
                options.coefficient = 1
                options.reaction = 0
                options.drift = 0
                options.robinCoefficient = 1
                options.quadratureDegree = []
                options.tolerance (1,1) double {mustBePositive,mustBeFinite} = 1e-10
                options.linearSolver = []
            end
            if space.Conformity~=conformity,error('mdemat:elliptic:Conformity','The scalar Poisson method requires %s conformity.',conformity);end
            if ~isempty(options.linearSolver)&&~isa(options.linearSolver,'mdemat.common.linalg.LinearSolver')
                error('mdemat:elliptic:LinearMethod','Provide an actual linear method.');
            end
            obj.Space=space;obj.Conformity=conformity;obj.Coefficient=options.coefficient;
            obj.Reaction=options.reaction;obj.Drift=options.drift;obj.RobinCoefficient=options.robinCoefficient;
            obj.QuadratureDegree=options.quadratureDegree;
            obj.Tolerance=options.tolerance;obj.ProvidedLinearMethod=options.linearSolver;
        end
    end
    methods (Sealed)
        function [solution,report]=solve(obj,source,options)
            arguments
                obj
                source
                options.dirichletFacets (1,:) double = obj.defaultDirichletFacets()
                options.dirichlet = 0
                options.neumannFacets (1,:) double = []
                options.neumann = 0
                options.robinFacets (1,:) double = []
                options.robin = 0
                options.constraints = []
                options.meanValue = 0
            end
            obj.assertIdle();obj.Running=true;guard=onCleanup(@()obj.endRun());
            obj.Solution=struct();obj.Report=struct();obj.Status="RUNNING";
            operationIdentity=[];
            try
                obj.Boundary=struct('Dirichlet',options.dirichletFacets,'Neumann',options.neumannFacets,'Robin',options.robinFacets);
                obj.validateBoundary();
                operationIdentity=obj.currentSpatialIdentity();
                if ~isempty(obj.PreparedSpatialIdentity)&&~isequaln(obj.PreparedSpatialIdentity,operationIdentity)
                    obj.clearSpatialCache();
                end
                if isempty(obj.Matrix)
                    matrix=obj.assembleOperator();
                    method=obj.createLinearSolver();
                    mdemat.application.internal.validateCoefficients(matrix,[obj.Space.NGlobalDofs,obj.Space.NGlobalDofs]);
                    obj.assertSpatialIdentity(operationIdentity);
                    obj.Matrix=matrix;obj.LinearMethod=method;obj.PreparedSpatialIdentity=operationIdentity;
                end
                A=obj.Matrix;b=obj.assembleRightHandSide(source,options);
                constraints=options.constraints;
                if isempty(constraints),constraints=obj.createConstraints(options.dirichletFacets,options.dirichlet);end
                [gauges,means]=obj.componentGauges(A,b,constraints,options.meanValue);
                [u,report]=obj.solveSystem(A,b,constraints,gauges,means);
                if ~report.Converged||any(~isfinite(u),'all'),error('mdemat:elliptic:LinearSolve','The finite-element candidate failed its physical residual contract.');end
                solution=obj.recoverSolution(u,constraints);
                if ~isstruct(solution)||~isscalar(solution)|| ...
                        ~all(isfield(solution,{'Space','U','Coefficients','Constraints'}))||solution.Space~=obj.Space
                    error('mdemat:application:InvalidCandidate','Recovery must retain the selected physical space and coefficient fields.');
                end
                mdemat.application.internal.validateCoefficients(solution.U,size(u));
                mdemat.application.internal.validateCoefficients(solution.Coefficients,size(u));
                if ~isequaln(solution.U,solution.Coefficients)
                    error('mdemat:application:InvalidCandidate','U and Coefficients must describe the same recovered field.');
                end
                obj.assertSpatialIdentity(operationIdentity);
                report.Algorithm=class(obj);report.LinearMethod=class(obj.LinearMethod);
                obj.Solution=solution;obj.Report=report;obj.Status="COMPLETED";
            catch failure
                obj.discardChangedSpatial(operationIdentity);
                obj.Status="FAILED";obj.Report=struct('Status','FAILED','ErrorIdentifier',failure.identifier,'ErrorMessage',failure.message);rethrow(failure);
            end
            clear guard
            mdemat.common.execution.acceptBoundary(struct('Kind','solved','Time',[], ...
                'Status','COMPLETED','Algorithm',class(obj)),solution,report);
        end
        function reset(obj)
            obj.assertIdle();obj.clearSpatialCache();
            obj.Solution=struct();obj.Report=struct();obj.Status="UNPREPARED";
        end
    end
    methods (Access=protected)
        function clearMethodCache(~)
            % Actual family components release their caches through this
            % stage; the public reset and matrix commit remain sealed.
        end
        function facets=defaultDirichletFacets(obj)
            facets=find(obj.Space.Topology.Facets.IsBoundary).';
        end
        function matrix=assembleOperator(obj)
            form=obj.createStiffnessForm();matrix=form.assemble();
            if ~(isnumeric(obj.Drift)&&isscalar(obj.Drift)&&obj.Drift==0)
                transport=obj.createConvectionForm();matrix=matrix+transport.assemble();
            end
            if ~isempty(obj.Boundary.Robin)
                boundary=obj.createRobinForm();matrix=matrix+boundary.assemble();
            end
        end
        function form=createConvectionForm(obj)
            form=mdemat.common.fem.ConvectionForm(obj.Space,obj.Space,coefficient=obj.Drift,quadratureDegree=obj.QuadratureDegree);
        end
        function form=createRobinForm(obj)
            form=mdemat.common.fem.BoundaryMassForm(obj.Space,obj.Space,facets=obj.Boundary.Robin, ...
                coefficient=obj.RobinCoefficient,quadratureDegree=obj.QuadratureDegree);
        end
        function b=assembleRightHandSide(obj,source,options)
            b=obj.assembleLoad(source);
            if ~isempty(options.neumannFacets),b=b+obj.assembleBoundaryLoad(options.neumannFacets,options.neumann);end
            if ~isempty(options.robinFacets),b=b+obj.assembleBoundaryLoad(options.robinFacets,options.robin);end
        end
        function parameters=spatialParameters(~)
            % Mathematical knobs added by a variant; exclude RHS and counters.
            % A change between operations invalidates the local spatial cache.
            parameters=struct();
        end
        function form=createStiffnessForm(obj)
            form=mdemat.common.fem.StiffnessForm(obj.Space,obj.Space,coefficient=obj.Coefficient, ...
                reaction=obj.Reaction,quadratureDegree=obj.QuadratureDegree);
        end
        function linear=createLinearSolver(obj)
            linear=obj.ProvidedLinearMethod;
            if isempty(linear),linear=mdemat.common.linalg.DirectSolver(tol=obj.Tolerance,preconditioner="none");end
        end
        function load=assembleLoad(obj,source)
            load=mdemat.common.fem.assembleLoad(obj.Space,source,quadratureDegree=obj.QuadratureDegree);
        end
        function load=assembleBoundaryLoad(obj,facets,source)
            load=mdemat.common.fem.assembleBoundaryLoad(obj.Space,source,facets=facets,quadratureDegree=obj.QuadratureDegree);
        end
        function constraints=createConstraints(obj,facets,values)
            constraints=mdemat.common.fem.dirichletConstraints(obj.Space,facets,values);
        end
        function [G,means]=componentGauges(obj,A,b,c,meanValue)
            space=obj.Space;G=sparse(0,space.NGlobalDofs);means=zeros(0,size(b,2));
            groups=mdemat.common.fem.internal.cellComponents(space);
            for k=1:numel(groups)
                indices=space.dofIndices(groups{k});ids=unique(indices);
                if isempty(space.Element.Recipe)
                    % Explicit expansions have coefficient functionals, not
                    % canonical point/moment duals. Use their actual fit.
                    one=zeros(space.NGlobalDofs,1);
                    one(indices(:))=space.fit(1,EI=groups{k}(:));
                else
                    one=mdemat.common.fem.interpolateField(space,1,elements=groups{k});
                end
                % Candidate null modes use this component's equation units;
                % another component or an absolute unit floor cannot hide it.
                unit=norm(one,Inf);
                rightScale=finitePositiveScale(norm(A(:,ids),Inf)*unit);
                constraintScale=finitePositiveScale(norm(c.Matrix(:,ids),Inf)*unit);
                if ~relativeZero(A*one,rightScale,obj.Tolerance)|| ...
                        ~relativeZero(c.Matrix*one,constraintScale,obj.Tolerance)
                    continue
                end
                % A small positive c or alpha is grounding, even when it is
                % tiny beside diffusion. Never replace that PDE by a mean.
                if obj.constantHasZeroOrderResponse(one,groups{k}),continue;end
                leftScale=finitePositiveScale(norm(A(ids,:),1)*unit);
                if ~relativeZero(one'*A,leftScale,obj.Tolerance)
                    error('mdemat:elliptic:NonselfadjointNullspace','A natural or periodic drift problem requires a verified left constant nullspace; use a coercive boundary or reaction.');
                end
                % Check every field in its actual load units. In particular,
                % an arbitrarily small constant source is incompatible.
                loadScale=finitePositiveScale(abs(one)'*abs(b));
                if ~relativeZero(one'*b,loadScale,obj.Tolerance)
                    error('mdemat:elliptic:IncompatibleNeumannData','Source and outward gradient flux violate componentwise compatibility.');
                end
                row=mdemat.common.fem.assembleLoad(space,1,elements=groups{k})';volume=row*one;
                G(end+1,:)=row/volume;
                mean=meanValue;if isscalar(mean),mean=repmat(mean,1,size(b,2));end
                if size(mean,1)>1,mean=mean(k,:);end
                means(end+1,:)=mean;
            end
        end
        function grounded=constantHasZeroOrderResponse(obj,one,elements)
            % Inspect physical zero-order terms only for a near-null mode.
            % The ordinary c=0/empty-Robin Poisson path creates no form.
            zeroReaction=isnumeric(obj.Reaction)&&isscalar(obj.Reaction)&&obj.Reaction==0;
            zeroRobin=isempty(obj.Boundary.Robin)|| ...
                isnumeric(obj.RobinCoefficient)&&isscalar(obj.RobinCoefficient)&&obj.RobinCoefficient==0;
            grounded=false;
            if zeroReaction&&zeroRobin,return;end
            if zeroRobin&&isnumeric(obj.Reaction)&&isscalar(obj.Reaction)
                grounded=true;return
            end
            reaction=zeros(size(one),'like',one);robin=reaction;
            if ~zeroReaction
                form=obj.createReactionForm(elements);reaction=form.apply(one);
            end
            if ~zeroRobin
                form=obj.createRobinForm();robin=form.apply(one);
            end
            % Resolve against zero-order arithmetic only, never diffusion or
            % the user tolerance. A single tiny positive term has ratio one;
            % signed/complex legacy cancellation has only a roundoff residue.
            reference=finitePositiveScale(abs(reaction)+abs(robin));
            grounded=~relativeZero(reaction+robin,reference,64*eps);
        end
        function form=createReactionForm(obj,elements)
            form=mdemat.common.fem.MassForm(obj.Space,obj.Space,coefficient=obj.Reaction, ...
                elements=elements,quadratureDegree=obj.QuadratureDegree);
        end
        function parameters=boundaryParameters(obj)
            parameters=struct('Robin',obj.Boundary.Robin);
        end
        function [u,report]=solveSystem(obj,A,b,constraints,gauges,means)
            [u,report]=mdemat.common.fem.internal.solveConstrained(A,b,constraints,obj.Tolerance,gauges,means,obj.LinearMethod);
        end
        function result=recoverSolution(obj,u,constraints)
            result=struct('Space',obj.Space,'Coefficients',u,'U',u,'Constraints',constraints);
        end
    end
    methods (Access=private)
        function identity=currentSpatialIdentity(obj)
            identity=mdemat.application.internal.spatialIdentity(obj.Space, ...
                struct('Method',obj.spatialParameters(),'Boundary',obj.boundaryParameters()));
        end
        function validateBoundary(obj)
            all=[];sets={obj.Boundary.Dirichlet,obj.Boundary.Neumann,obj.Boundary.Robin};
            for k=1:numel(sets)
                ids=sets{k};
                if any(~isfinite(ids)|ids~=fix(ids)|ids<1|ids>numel(obj.Space.Topology.Facets.IsBoundary))|| ...
                        any(~obj.Space.Topology.Facets.IsBoundary(ids))||numel(unique(ids))~=numel(ids)
                    error('mdemat:elliptic:BoundaryFacet','Boundary sets must contain distinct exterior facets.');
                end
                all=[all,ids]; %#ok<AGROW>
            end
            if numel(unique(all))~=numel(all),error('mdemat:elliptic:BoundaryOverlap','Dirichlet, Neumann and Robin facets overlap.');end
        end
        function assertSpatialIdentity(obj,identity)
            if ~isequaln(identity,obj.currentSpatialIdentity())
                error('mdemat:application:SpatialParametersChanged','Spatial mathematics changed during an active operation.');
            end
        end
        function discardChangedSpatial(obj,identity)
            try,same=~isempty(identity)&&isequaln(identity,obj.currentSpatialIdentity());catch,same=false;end
            if ~same,obj.clearSpatialCache();end
        end
        function clearSpatialCache(obj)
            obj.Matrix=[];obj.LinearMethod=[];obj.PreparedSpatialIdentity=[];obj.clearMethodCache();
        end
        function assertIdle(obj)
            if obj.Running,error('mdemat:elliptic:Busy','An active variational solve cannot be reentered or reset.');end
        end
        function endRun(obj),obj.Running=false;end
    end
end

function zero=relativeZero(value,scale,tolerance)
% No bare equation-unit floor: a zero reference requires exact zero.
zeroScale=scale==0;denominator=scale;denominator(zeroScale)=1;
magnitude=max(abs(real(value)),abs(imag(value)));
zero=all(isfinite(value),'all')&&all(isfinite(scale),'all')&& ...
    all(magnitude./denominator<=tolerance,'all')&&~any(magnitude.*zeroScale~=0,'all');
end
function scale=finitePositiveScale(scale)
% Saturation is a lower bound on an overflowing positive reference, so it
% tightens acceptance rather than allowing a finite defect divided by Inf.
overflow=isinf(scale)&scale>0;scale(overflow)=realmax(class(scale));
end
