classdef HeatSolver < handle
    %HEATSOLVER Conforming capacity-weighted diffusion/reaction evolution.
    %   M*u_t+K*u=b; with u=P*z+g(t),
    %   (P'*M*P)*z_t= P'*(b-K*g-M*g_t)-P'*K*P*z.
    %   Geometry, basis, density and diffusivity are fixed during an object's
    %   prepared lifetime. Repeated solves reuse spatial operators and reset
    %   temporal memory. Call reset before reevaluating coefficient callbacks.
    %   K includes reaction and fixed Robin mass; Neumann/Robin loads and
    %   Dirichlet data belong to each solve. Natural data is outward K*grad(u)
    %   or outward K*grad(u)+alpha*u, respectively. No energy-conservation
    %   claim is made: source-free positive diffusion dissipates mass energy.
    %   A fully prescribed space has no ODE unknowns: its result timestamp
    %   supplies Time and ReducedState remains empty, with zero temporal steps.
    properties (SetAccess=private)
        Space
        Method
        Mass = []
        Stiffness = []
        Solution = struct()
        Report = struct()
        Status = "UNPREPARED"
    end
    properties (Dependent,SetAccess=private)
        Time % Read-only accepted time from the owned integrator
        ReducedState % Read-only current reduced coefficients
    end
    properties (Access=private)
        Coefficient
        Density
        Reaction
        RobinFacets
        RobinCoefficient
        QuadratureDegree
        Tolerance
        Integrator
        PreparedSpatialIdentity = []
        Running = false
        ConstraintMap = []
        ReducedMass = []
        ReducedStiffness = []
    end
    methods
        function obj=HeatSolver(space,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                options.coefficient = 1
                options.density = 1
                options.reaction = 0
                options.robinFacets (1,:) double = []
                options.robinCoefficient = 0
                options.quadratureDegree = []
                options.method (1,1) string = "be"
                options.integrator = []
                options.tolerance (1,1) double {mustBePositive,mustBeFinite} = 1e-10
            end
            if space.Conformity~="H1",error('mdemat:parabolic:Conformity','Conforming heat requires H1.');end
            obj.Space=space;obj.Method=options.method;obj.Coefficient=options.coefficient;
            obj.Density=options.density;obj.QuadratureDegree=options.quadratureDegree;
            obj.Reaction=options.reaction;obj.RobinFacets=options.robinFacets;
            obj.RobinCoefficient=options.robinCoefficient;
            validateBoundaryFacets(space,options.robinFacets);
            obj.Tolerance=options.tolerance;
            if isempty(options.integrator)
                obj.Integrator=mdemat.common.ode.createIntegrator(options.method);
            elseif isa(options.integrator,'mdemat.common.ode.OdeIntegrator')&&isscalar(options.integrator)
                obj.Integrator=options.integrator;obj.Method=options.integrator.Method;
            else
                error('mdemat:parabolic:Integrator','Heat evolution requires an ordinary ODE method object.');
            end
        end
        function prepare(obj)
            %PREPARE Commit both operators together; callbacks cannot reenter.
            % Failure preserves compatible caches, integrator state and solution.
            % A changed spatial identity discards the now-incompatible cache.
            obj.assertIdle();obj.Running=true;
            runGuard=onCleanup(@()obj.endRun()); %#ok<NASGU>
            obj.Report=struct();obj.Status="RUNNING";
            operationIdentity=[];
            try
                operationIdentity=obj.currentSpatialIdentity();
                reused=~isempty(obj.Mass)&&isequaln(obj.PreparedSpatialIdentity,operationIdentity);obj.prepareOperators(operationIdentity);
                obj.assertSpatialIdentity(operationIdentity);
                obj.Status="READY";
                obj.Report=struct('Status','READY','Stage','Assembly', ...
                    'ReusedSpatialOperators',reused, ...
                    'SolutionAvailable',~isempty(fieldnames(obj.Solution)));
            catch failure
                obj.discardChangedSpatial(operationIdentity);
                obj.Status="FAILED";
                obj.Report=struct('Status','FAILED','Stage','Assembly', ...
                    'ErrorIdentifier',failure.identifier,'ErrorMessage',failure.message, ...
                    'SolutionAvailable',~isempty(fieldnames(obj.Solution)));
                rethrow(failure);
            end
        end
        function [solution,report,history]=solve(obj,initial,finalTime,options)
            arguments
                obj
                initial (:,:) {mustBeNumeric,mustBeFinite}
                finalTime (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
                options.source = 0
                options.sourceTime = []
                options.dirichletTime = []
                options.dirichletTimeDerivative = []
                options.dirichletFacets (1,:) double = setdiff(find(obj.Space.Topology.Facets.IsBoundary).',obj.RobinFacets)
                options.dirichlet = 0
                options.neumannFacets (1,:) double = []
                options.neumann = 0
                options.neumannTime = []
                options.robin = 0
                options.robinTime = []
                options.constraints = []
                options.dt (1,1) double {mustBePositive,mustBeFinite} = finalTime/100
                options.storeHistory (1,1) logical = false
                options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
                options.observer = []
                options.stop = []
                options.maxAcceptedSteps (1,1) double {mustBeNonnegative} = Inf
            end
            obj.assertIdle();obj.Running=true;
            runGuard=onCleanup(@()obj.endRun()); %#ok<NASGU>
            obj.Solution=struct();obj.Report=struct();obj.Status="RUNNING";
            space=obj.Space;stage='Initialization';
            operationIdentity=[];
            try
                obj.Integrator.reset();
                operationIdentity=obj.currentSpatialIdentity();
                if space.Conformity~="H1",error('mdemat:parabolic:Conformity','Conforming heat requires H1.');end
                if size(initial,1)~=space.NGlobalDofs,error('mdemat:parabolic:InitialShape','Initial values require ng coefficient rows.');end
                validateBoundaryFacets(space,options.dirichletFacets);
                validateBoundaryFacets(space,options.neumannFacets);
                if ~isempty(intersect(options.dirichletFacets,options.neumannFacets))|| ...
                        ~isempty(intersect(options.dirichletFacets,obj.RobinFacets))|| ...
                        ~isempty(intersect(options.neumannFacets,obj.RobinFacets))
                    error('mdemat:parabolic:BoundaryOverlap','Dirichlet, Neumann and Robin facets must be disjoint.');
                end
                if ~isempty(options.neumannTime)&&~isa(options.neumannTime,'function_handle')|| ...
                        ~isempty(options.robinTime)&&~isa(options.robinTime,'function_handle')
                    error('mdemat:parabolic:BoundaryTime','Time-dependent natural data uses a function (t,X).');
                end
                if ~isempty(options.neumannTime)&&isempty(options.neumannFacets)|| ...
                        ~isempty(options.robinTime)&&isempty(obj.RobinFacets)
                    error('mdemat:parabolic:BoundaryFacet','Time-dependent natural data requires its declared exterior facets.');
                end
                stage='Assembly';reused=~isempty(obj.Mass)&&isequaln(obj.PreparedSpatialIdentity,operationIdentity);obj.prepareOperators(operationIdentity);M=obj.Mass;K=obj.Stiffness;
                volumeLoad=obj.assembleLoad(options.source);
                natural=struct('FixedLoad',zeros(size(volumeLoad),'like',volumeLoad), ...
                    'NeumannFacets',options.neumannFacets,'NeumannTime',options.neumannTime, ...
                    'RobinFacets',obj.RobinFacets,'RobinTime',options.robinTime);
                if isempty(options.neumannTime)&&~isempty(options.neumannFacets)
                    natural.FixedLoad=natural.FixedLoad+obj.assembleBoundaryLoad(options.neumannFacets,options.neumann);
                end
                if isempty(options.robinTime)&&~isempty(obj.RobinFacets)
                    natural.FixedLoad=natural.FixedLoad+obj.assembleBoundaryLoad(obj.RobinFacets,options.robin);
                end
                b=volumeLoad+natural.FixedLoad;
                if size(b,2)==1&&size(initial,2)>1,b=repmat(b,1,size(initial,2));end
                dynamicBoundary=~isempty(options.dirichletTime);
                if dynamicBoundary&&(~isa(options.dirichletTime,'function_handle')||~isa(options.dirichletTimeDerivative,'function_handle'))
                    error('mdemat:parabolic:BoundaryDerivative','Time-dependent Dirichlet data requires an explicit dirichletTimeDerivative(t,X).');
                end
                if dynamicBoundary&&~isempty(options.constraints),error('mdemat:parabolic:BoundaryDerivative','Use dirichletTime with facet data rather than a separate static constraint record.');end
                c=options.constraints;
                if dynamicBoundary,c=mdemat.common.fem.dirichletConstraints(space,options.dirichletFacets,@(X) options.dirichletTime(0,X));
                elseif isempty(c),c=mdemat.common.fem.dirichletConstraints(space,options.dirichletFacets,options.dirichlet);end
                if norm(c.Matrix*initial-c.Values,'fro')>obj.Tolerance*max(1,norm(initial,'fro'))
                    error('mdemat:parabolic:InitialBoundary','Initial coefficients violate the static essential boundary data.');
                end
                [Kr,br]=obj.reduceSystem(b,c);Mr=obj.ReducedMass;
                g=c.g0;if size(g,2)==1&&size(initial,2)>1,g=repmat(g,1,size(initial,2));end
                z=c.P\(initial-g);
                if isempty(z)
                    c=constraintsAt(finalTime);u=obj.expandSolution(zeros(0,size(initial,2)),c);
                    report=struct('Status','COMPLETED','Converged',true,'Steps',0,'FinalTime',finalTime);history=struct('Time',finalTime,'Coefficients',u(:),'CoefficientShape',size(u),'Stored',options.storeHistory);
                else
                    % Each field is a column sharing the same physical operators and factor.
                    % Preserve that layout instead of constructing kron(I_fields,M/K).
                    rhs=br;
                    hasNatural=~isempty(options.neumannFacets)||~isempty(obj.RobinFacets);
                    if dynamicBoundary||~isempty(options.sourceTime)|| ...
                            ~isempty(options.neumannTime)||~isempty(options.robinTime)
                        argumentsSource={space,options.sourceTime,options.dirichletTime, ...
                            options.dirichletTimeDerivative,options.dirichletFacets, ...
                            b,c,M,K,obj.QuadratureDegree,size(initial,2)};
                        if hasNatural
                            argumentsSource{6}=volumeLoad;
                            argumentsSource{end+1}=natural;
                        end
                        rhs=obj.createTimeSource(argumentsSource{:});
                    end
                    problem=struct('Mass',Mr,'Linear',-Kr,'Source',rhs, ...
                        'Method',obj.Method,'NonlinearTolerance',obj.Tolerance);
                    stepSizes=zeros(0,1);
                    sample=[];
                    if ~isempty(mdemat.common.execution.currentControl())||~isempty(options.observer),sample=@physicalSample;end
                    stage='Integration';
                    [z,execution]=obj.Integrator.solve(problem,z,[0,finalTime],dt=options.dt, ...
                        history=options.storeHistory,runtime=options.runtime,observer=@observe,sample=sample, ...
                        stop=options.stop,maxAcceptedSteps=options.maxAcceptedSteps);
                    report=execution;report.Steps=execution.AcceptedSteps;
                    report.StepSizes=stepSizes;report.Completed=strcmp(execution.Status,'COMPLETED');
                    history=struct('Time',0,'Coefficients',[],'CoefficientShape',size(initial),'Stored',options.storeHistory);
                    if options.storeHistory
                        history.Time=execution.History.Time;
                        reducedHistory=zeros(numel(z),numel(history.Time),'like',initial);
                        fullHistory=zeros(numel(initial),numel(history.Time),'like',initial);
                        for j=1:numel(history.Time)
                            zj=execution.History.State{j};reducedHistory(:,j)=zj(:);
                            cj=constraintsAt(history.Time(j));uj=obj.expandSolution(zj,cj);
                            mdemat.application.internal.validateCoefficients(uj,size(initial));
                            fullHistory(:,j)=uj(:);
                        end
                        history.ReducedCoefficients=reducedHistory;history.Coefficients=fullHistory;
                    end
                    c=constraintsAt(execution.FinalTime);u=obj.expandSolution(z,c);report.Converged=report.Completed;
                end
                stage='Finalization';
                mdemat.application.internal.validateCoefficients(u,size(initial));
                acceptedTime=finalTime;if ~isempty(z),acceptedTime=execution.FinalTime;end
                solution=struct('Space',space,'Coefficients',u,'U',u,'Time',acceptedTime,'Constraints',c);
                report.BoundaryResidualNorm=norm(c.Matrix*u-c.Values,'fro');
                report.Energy=real(sum(conj(u).*(M*u),1))/2;
                report.ReusedSpatialOperators=reused;
                obj.assertSpatialIdentity(operationIdentity);
                obj.Solution=solution;obj.Report=report;obj.Status=string(report.Status);
            catch failure
                if mdemat.common.execution.isStopped(failure)
                    control=mdemat.common.execution.currentControl();obj.Status="PARTIAL";
                    if ~isempty(control)&&~isempty(fieldnames(control.Snapshot))
                        obj.Solution=control.Snapshot.Value;obj.Report=control.Snapshot.Report;
                    end
                    rethrow(failure);
                end
                obj.discardChangedSpatial(operationIdentity);
                obj.Status="FAILED";obj.Solution=struct();
                obj.Report=struct('Status','FAILED','Stage',stage, ...
                    'ErrorIdentifier',failure.identifier,'ErrorMessage',failure.message, ...
                    'AcceptedTime',obj.Integrator.Time, ...
                    'ReducedStateAvailable',~isempty(obj.Integrator.State));
                rethrow(failure);
            end
            function observe(event,payload)
                if strcmp(event.Kind,'accepted'),stepSizes(end+1,1)=event.StepSize;end
                control=mdemat.common.execution.currentControl();
                if ~isempty(control)&&~isempty(payload)&&strcmp(event.Kind,'prepared')
                    control.addVisualization('InterpolationPolicy',"linearSamples");
                    control.prepareObservation(payload,event);
                elseif ~isempty(control)&&~isempty(payload)
                    control.replaceSnapshot(payload,event);
                end
                if ~isempty(options.observer),options.observer(event,payload);end
            end
            function value=physicalSample(~,reduced,time)
                ct=constraintsAt(time);physical=obj.expandSolution(reduced,ct);
                mdemat.application.internal.validateCoefficients(physical,size(initial));
                value=struct('Space',space,'Coefficients',physical,'U',physical,'Time',time,'Constraints',ct);
            end
            function ct=constraintsAt(t)
                if dynamicBoundary
                    ct=mdemat.common.fem.dirichletConstraints(space,options.dirichletFacets,@(X) options.dirichletTime(t,X));
                    if ~isequal(ct.P,c.P)||~isequal(ct.Matrix,c.Matrix),error('mdemat:parabolic:MovingConstraints','The heat reduction requires a fixed constraint matrix P.');end
                else
                    ct=c;
                end
            end

        end
        function value=get.Time(obj)
            value=obj.Integrator.Time;
            if isempty(obj.Integrator.State) && isfield(obj.Solution,'Time'),value=obj.Solution.Time;end
        end
        function value=get.ReducedState(obj)
            value=obj.Integrator.State;
        end
        function reset(obj)
            obj.assertIdle();
            obj.Integrator.reset();obj.clearSpatialCache();obj.Solution=struct();obj.Report=struct();
            obj.Status="UNPREPARED";
        end
    end
    methods (Access=protected)
        function parameters=spatialParameters(~)
            % Mathematical knobs added by a variant; exclude RHS and counters.
            % A change between operations invalidates the local spatial cache.
            parameters=struct();
        end
        function form=createMassForm(obj)
            form=mdemat.common.fem.MassForm(obj.Space,obj.Space, ...
                coefficient=obj.Density,quadratureDegree=obj.QuadratureDegree);
        end
        function form=createStiffnessForm(obj)
            form=mdemat.common.fem.StiffnessForm(obj.Space,obj.Space, ...
                coefficient=obj.Coefficient,reaction=obj.Reaction,quadratureDegree=obj.QuadratureDegree);
        end
        function form=createRobinForm(obj)
            form=mdemat.common.fem.BoundaryMassForm(obj.Space,obj.Space, ...
                facets=obj.RobinFacets,coefficient=obj.RobinCoefficient,quadratureDegree=obj.QuadratureDegree);
        end
        function load=assembleBoundaryLoad(obj,facets,values)
            load=mdemat.common.fem.assembleBoundaryLoad(obj.Space,values, ...
                facets=facets,quadratureDegree=obj.QuadratureDegree);
        end
        function load=assembleLoad(obj,source)
            load=mdemat.common.fem.assembleLoad(obj.Space,source,quadratureDegree=obj.QuadratureDegree);
        end
        function [mass,stiffness]=reduceOperators(obj,P)
            mass=P'*obj.Mass*P;stiffness=P'*obj.Stiffness*P;
        end
        function rhs=reduceLoad(obj,P,load,lift)
            rhs=P'*(load-obj.Stiffness*lift);
        end
        function values=expandSolution(~,reduced,constraints)
            values=mdemat.common.fem.expandSolution(reduced,constraints);
        end
        function source=createTimeSource(~,varargin)
            % Return a detached numerical action; no owner reference cycle.
            source=heatSource(varargin{:});
        end
    end
    methods (Access=private)
        function identity=currentSpatialIdentity(obj)
            identity=mdemat.application.internal.spatialIdentity(obj.Space,obj.spatialParameters());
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
            obj.Mass=[];obj.Stiffness=[];obj.ConstraintMap=[];obj.ReducedMass=[];obj.ReducedStiffness=[];obj.PreparedSpatialIdentity=[];
        end
        function prepareOperators(obj,identity)
            if ~isempty(obj.Mass)&&isequaln(obj.PreparedSpatialIdentity,identity),return;end
            massForm=obj.createMassForm();stiffnessForm=obj.createStiffnessForm();
            mass=massForm.assemble();stiffness=stiffnessForm.assemble();
            if ~isempty(obj.RobinFacets)
                robinForm=obj.createRobinForm();stiffness=stiffness+robinForm.assemble();
            end
            shape=[obj.Space.NGlobalDofs,obj.Space.NGlobalDofs];
            mdemat.application.internal.validateCoefficients(mass,shape);
            mdemat.application.internal.validateCoefficients(stiffness,shape);
            obj.assertSpatialIdentity(identity);
            obj.Mass=mass;obj.Stiffness=stiffness;obj.PreparedSpatialIdentity=identity;
            obj.ConstraintMap=[];obj.ReducedMass=[];obj.ReducedStiffness=[];
        end
        function assertIdle(obj)
            if obj.Running,error('mdemat:parabolic:Busy','An active heat operation cannot be reentered, prepared or reset from its callbacks.');end
        end
        function endRun(obj)
            obj.Running=false;
        end
        function [matrix,rhs]=reduceSystem(obj,loadVector,constraints)
            if constraints.NGlobalDofs~=obj.Space.NGlobalDofs || size(loadVector,1)~=obj.Space.NGlobalDofs
                error('mdemat:fem:ConstraintShape','System rows/columns differ from constraint space.');
            end
            lift=constraints.g0;
            if size(lift,2)==1 && size(loadVector,2)>1,lift=repmat(lift,1,size(loadVector,2));end
            if size(lift,2)~=size(loadVector,2),error('mdemat:fem:ConstraintShape','Lift field count differs from RHS.');end
            P=constraints.P;
            if isempty(obj.ConstraintMap) || ~isequal(obj.ConstraintMap,P)
                [mass,stiffness]=obj.reduceOperators(P);
                obj.ReducedMass=mass;obj.ReducedStiffness=stiffness;obj.ConstraintMap=P;
            end
            matrix=obj.ReducedStiffness;rhs=obj.reduceLoad(P,loadVector,lift);
        end
    end
end

function source=heatSource(space,sourceTime,dirichletTime,dirichletDerivative,facets,loadVector,constraints,mass,stiffness,quadratureDegree,nFields,natural)
% This factory owns no solver/integrator handle or evolving state.
if nargin<12,natural=[];end
source=@evaluate;
    function rhs=evaluate(t)
        if isempty(dirichletTime)
            ct=constraints;dlift=zeros(size(ct.g0),'like',ct.g0);
        else
            ct=mdemat.common.fem.dirichletConstraints(space,facets,@(X)dirichletTime(t,X));
            if ~isequal(ct.P,constraints.P)||~isequal(ct.Matrix,constraints.Matrix)
                error('mdemat:parabolic:MovingConstraints','The heat reduction requires a fixed constraint matrix P.');
            end
            derivative=mdemat.common.fem.dirichletConstraints(space,facets,@(X)dirichletDerivative(t,X));
            dlift=derivative.g0;
        end
        lift=ct.g0;
        if size(lift,2)==1&&nFields>1,lift=repmat(lift,1,nFields);end
        if size(dlift,2)==1&&nFields>1,dlift=repmat(dlift,1,nFields);end
        if isempty(sourceTime),bt=loadVector;
        else,bt=mdemat.common.fem.assembleLoad(space,@(X)sourceTime(t,X),quadratureDegree=quadratureDegree);end
        if ~isempty(natural)
            bt=bt+natural.FixedLoad;
            if ~isempty(natural.NeumannTime)&&~isempty(natural.NeumannFacets)
                bt=bt+mdemat.common.fem.assembleBoundaryLoad(space,@(X)natural.NeumannTime(t,X), ...
                    facets=natural.NeumannFacets,quadratureDegree=quadratureDegree);
            end
            if ~isempty(natural.RobinTime)&&~isempty(natural.RobinFacets)
                bt=bt+mdemat.common.fem.assembleBoundaryLoad(space,@(X)natural.RobinTime(t,X), ...
                    facets=natural.RobinFacets,quadratureDegree=quadratureDegree);
            end
        end
        if size(bt,2)==1&&nFields>1,bt=repmat(bt,1,nFields);end
        rhs=ct.P'*(bt-stiffness*lift-mass*dlift);
    end
end

function validateBoundaryFacets(space,ids)
boundary=space.Topology.Facets.IsBoundary;
if any(~isfinite(ids)|ids~=fix(ids)|ids<1|ids>numel(boundary))|| ...
        numel(unique(ids))~=numel(ids)||any(~boundary(ids))
    error('mdemat:parabolic:BoundaryFacet','Boundary facets must be unique exterior facet IDs.');
end
end
