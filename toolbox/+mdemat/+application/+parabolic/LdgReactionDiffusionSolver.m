classdef LdgReactionDiffusionSolver < handle
    %LDGREACTIONDIFFUSIONSOLVER rho*u_t-div(K grad u)+c*u=s on affine DG spaces.
    % The assembly supplies positive elliptic stiffness A and physical mass;
    % the actual ODE method solves M_rho*Cdot=-A*C+load(t). Columns are fields.
    % Coefficients and boundary facet sets are fixed for this owner's prepared
    % lifetime. Call reset after changing captured coefficient callback data.
    properties (SetAccess=private)
        Space
        Integrator
        Assembly = []
        Mass = []
        Stiffness = []
        Solution = struct()
        Report = struct()
        Status = "UNPREPARED"
    end
    properties (Dependent,SetAccess=private)
        Time
    end
    properties (Access=private)
        Parameters
        Density
        QuadratureDegree
        PreparedIdentity = []
        Running = false
    end
    methods
        function obj=LdgReactionDiffusionSolver(space,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                options.coefficient = 1
                options.density = 1
                options.reaction = 0
                options.boundaryType (1,1) string {mustBeMember(options.boundaryType,["mixed","periodic"])} = "mixed"
                options.neumannFacets (1,:) double = []
                options.robinFacets (1,:) double = []
                options.dirichletFacets (1,:) double = find(space.Topology.Facets.IsBoundary).'
                options.robinCoefficient = 0
                options.penalty (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 1
                options.quadratureDegree = []
                options.method (1,1) string = "be"
                options.integrator = []
            end
            if space.Conformity~="L2"||space.Element.ValueShape~=1
                error('mdemat:parabolic:Conformity','LDG diffusion uses a scalar L2 basis; field columns are independent components.');
            end
            obj.Space=space;obj.QuadratureDegree=options.quadratureDegree;
            obj.Density=mdemat.application.internal.positiveCoefficient(options.density,space.NDims,"density");
            options.coefficient=mdemat.application.internal.positiveCoefficient(options.coefficient,space.NDims,"diffusion");
            options.reaction=mdemat.application.internal.positiveCoefficient(options.reaction,space.NDims,"reaction");
            options.robinCoefficient=mdemat.application.internal.positiveCoefficient(options.robinCoefficient,space.NDims,"Robin");
            method=options.integrator;
            if isempty(method),method=mdemat.common.ode.createIntegrator(options.method);end
            if ~isa(method,'mdemat.common.ode.OdeIntegrator')||~isscalar(method)
                error('mdemat:parabolic:Integrator','Supply an actual ordinary ODE method object.');
            end
            obj.Integrator=method;
            options=rmfield(options,{'density','method','integrator'});obj.Parameters=options;
        end
        function [solution,report,history]=solve(obj,initial,finalTime,options)
            arguments
                obj
                initial (:,:) double {mustBeFinite}
                finalTime (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
                options.dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = finalTime/100
                options.source = 0
                options.sourceTime = []
                options.dirichlet = 0
                options.dirichletTime = []
                options.neumann = 0
                options.neumannTime = []
                options.robin = 0
                options.robinTime = []
                options.storeHistory (1,1) logical = false
                options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
                options.observer = []
                options.stop = []
                options.maxAcceptedSteps (1,1) double {mustBeNonnegative} = Inf
            end
            obj.assertIdle();obj.Running=true;guard=onCleanup(@()obj.endRun()); %#ok<NASGU>
            obj.Solution=struct();obj.Report=struct();obj.Status="RUNNING";
            stage='Initialization';identity=[];
            try
                obj.Integrator.reset();
                if size(initial,1)~=obj.Space.NGlobalDofs||size(initial,2)<1
                    error('mdemat:parabolic:InitialShape','Initial canonical coefficients require ng rows and one or more fields.');
                end
                timeFields={'sourceTime','dirichletTime','neumannTime','robinTime'};
                for k=1:numel(timeFields)
                    value=options.(timeFields{k});
                    if ~isempty(value)&&~isa(value,'function_handle')
                        error('mdemat:parabolic:TimeData','Time data requires an explicit callback (t,X).');
                    end
                end
                sets={obj.Parameters.dirichletFacets,obj.Parameters.neumannFacets,obj.Parameters.robinFacets};
                times={options.dirichletTime,options.neumannTime,options.robinTime};
                for k=1:numel(sets)
                    if ~isempty(times{k})&&(isempty(sets{k})||obj.Parameters.boundaryType=="periodic")
                        error('mdemat:parabolic:BoundaryFacet','Time-dependent boundary data requires its declared exterior facets.');
                    end
                end
                identity=mdemat.application.internal.spatialIdentity(obj.Space,obj.spatialParameters());
                reused=~isempty(obj.Mass)&&isequaln(obj.PreparedIdentity,identity);stage='Assembly';
                obj.prepareOperators(identity);assembly=obj.Assembly;
                dynamic=~isempty(options.sourceTime)||~isempty(options.dirichletTime)|| ...
                    ~isempty(options.neumannTime)||~isempty(options.robinTime);
                if dynamic
                    source=obj.createTimeSource(assembly,options,size(initial,2));
                else
                    source=obj.assembleLoad(assembly,options.source,options.dirichlet,options.neumann,options.robin,size(initial,2));
                    if size(source,2)==1&&size(initial,2)>1,source=repmat(source,1,size(initial,2));end
                    mdemat.application.internal.validateCoefficients(source,size(initial));
                end
                problem=struct('Mass',obj.Mass,'Linear',-obj.Stiffness,'Source',source);
                stage='Integration';
                observer=[];
                if ~isempty(mdemat.common.execution.currentControl())||~isempty(options.observer),observer=@observe;end
                [u,execution]=obj.Integrator.solve(problem,initial,[0,finalTime],dt=options.dt, ...
                    history=options.storeHistory,runtime=options.runtime,observer=observer, ...
                    stop=options.stop,maxAcceptedSteps=options.maxAcceptedSteps);
                stage='Recovery';
                boundary=sampleTime(options.dirichlet,options.dirichletTime,execution.FinalTime);
                [gradient,flux]=obj.recoverFlux(u,boundary);
                mdemat.application.internal.validateCoefficients(u,size(initial));
                if ~isequaln(identity,mdemat.application.internal.spatialIdentity(obj.Space,obj.spatialParameters()))
                    error('mdemat:application:SpatialParametersChanged','Spatial mathematics changed during diffusion evolution.');
                end
                solution=struct('Space',obj.Space,'U',u,'Coefficients',u,'Gradient',gradient, ...
                    'Flux',flux,'Time',execution.FinalTime);
                report=execution;report.Completed=strcmp(execution.Status,'COMPLETED');report.Converged=report.Completed;
                report.ReusedSpatialOperators=reused;report.Algorithm=class(obj);
                one=obj.Space.fit(1);massRow=one'*obj.Mass;
                report.InitialMass=massRow*initial;report.FinalMass=massRow*u;
                report.MassChange=massRow*(u-initial);
                report.Energy=real(sum(conj(u).*(obj.Mass*u),1))/2;
                report.MassScope='Capacity-weighted physical mass; source, reaction and boundary flux may change it';
                history=struct('Time',execution.FinalTime,'Coefficients',[], ...
                    'CoefficientShape',size(initial),'Stored',options.storeHistory);
                if options.storeHistory
                    history.Time=execution.History.Time;
                    history.Coefficients=zeros(numel(initial),numel(history.Time),'like',initial);
                    for k=1:numel(history.Time),history.Coefficients(:,k)=execution.History.State{k}(:);end
                end
                obj.Solution=solution;obj.Report=report;obj.Status=string(execution.Status);
            catch failure
                if mdemat.common.execution.isStopped(failure)
                    control=mdemat.common.execution.currentControl();obj.Status="PARTIAL";
                    if ~isempty(control)&&~isempty(fieldnames(control.Snapshot))
                        obj.Solution=control.Snapshot.Value;obj.Report=control.Snapshot.Report;
                    end
                    rethrow(failure);
                end
                try,same=~isempty(identity)&&isequaln(identity,mdemat.application.internal.spatialIdentity(obj.Space,obj.spatialParameters()));catch,same=false;end
                if ~same
                    obj.clearSpatial();
                end
                obj.Status="FAILED";obj.Report=struct('Status','FAILED','Stage',stage, ...
                    'AcceptedTime',obj.Integrator.Time,'ErrorIdentifier',failure.identifier,'ErrorMessage',failure.message);
                rethrow(failure);
            end
            function observe(event,~)
                value=struct('Space',obj.Space,'U',obj.Integrator.State, ...
                    'Coefficients',obj.Integrator.State,'Time',event.Time);
                control=mdemat.common.execution.currentControl();
                if ~isempty(control)&&strcmp(event.Kind,'prepared')
                    control.addVisualization('InterpolationPolicy',"linearSamples");
                    control.prepareObservation(value,event);
                elseif ~isempty(control),control.replaceSnapshot(value,event);end
                if ~isempty(options.observer),options.observer(event,value);end
            end
        end
        function reset(obj)
            obj.assertIdle();obj.Integrator.reset();obj.clearSpatial();
            obj.Solution=struct();obj.Report=struct();obj.Status="UNPREPARED";
        end
        function value=get.Time(obj),value=obj.Integrator.Time;end
    end
    methods (Access=protected)
        function parameters=spatialParameters(~),parameters=struct();end
        function assembly=createAssembly(obj)
            args=namedargs2cell(obj.Parameters);assembly=mdemat.custom.dg.LdgEllipticAssembly(obj.Space,args{:});
        end
        function form=createMassForm(obj)
            form=mdemat.common.fem.MassForm(obj.Space,obj.Space,coefficient=obj.Density,quadratureDegree=obj.QuadratureDegree);
        end
        function b=assembleLoad(~,assembly,source,dirichlet,neumann,robin,nFields)
            b=assembly.assembleLoad(source,dirichlet=dirichlet,neumann=neumann,robin=robin,nFields=nFields);
        end
        function [gradient,flux]=recoverFlux(obj,u,boundary)
            [gradient,flux]=obj.Assembly.recoverFlux(u,dirichlet=boundary);
        end
        function source=createTimeSource(~,assembly,request,nFields)
            % Retain only the actual assembly and mathematical data. The
            % integrator must not retain a callback cycle to its solver.
            source=diffusionSource(assembly,request,nFields);
        end
    end
    methods (Access=private)
        function prepareOperators(obj,identity)
            if ~isempty(obj.Mass)&&isequaln(obj.PreparedIdentity,identity),return;end
            assembly=obj.createAssembly();[stiffness,~,~]=assembly.assembleSystem();
            form=obj.createMassForm();mass=form.assemble();shape=[obj.Space.NGlobalDofs,obj.Space.NGlobalDofs];
            mdemat.application.internal.validateCoefficients(mass,shape);
            mdemat.application.internal.validateCoefficients(stiffness,shape);
            if ~isequaln(identity,mdemat.application.internal.spatialIdentity(obj.Space,obj.spatialParameters()))
                error('mdemat:application:SpatialParametersChanged','Spatial mathematics changed during diffusion assembly.');
            end
            obj.Assembly=assembly;obj.Mass=mass;obj.Stiffness=stiffness;obj.PreparedIdentity=identity;
        end
        function assertIdle(obj)
            if obj.Running,error('mdemat:parabolic:Busy','A running diffusion owner cannot be reentered, reset or reconfigured.');end
        end
        function clearSpatial(obj),obj.Assembly=[];obj.Mass=[];obj.Stiffness=[];obj.PreparedIdentity=[];end
        function endRun(obj),obj.Running=false;end
    end
end

function source=diffusionSource(assembly,request,nFields)
data=rmfield(request,{'dt','storeHistory','runtime','observer','stop','maxAcceptedSteps'});
source=@loadAt;
    function b=loadAt(t)
        b=assembly.assembleLoad(sampleTime(data.source,data.sourceTime,t), ...
            dirichlet=sampleTime(data.dirichlet,data.dirichletTime,t), ...
            neumann=sampleTime(data.neumann,data.neumannTime,t), ...
            robin=sampleTime(data.robin,data.robinTime,t),nFields=nFields);
        if size(b,2)==1&&nFields>1,b=repmat(b,1,nFields);end
        mdemat.application.internal.validateCoefficients(b,[assembly.Space.NGlobalDofs,nFields]);
    end
end

function values=sampleTime(static,timeFunction,t)
if isempty(timeFunction)
    values=static;
elseif isa(timeFunction,'function_handle')
    values=@(X)timeFunction(t,X);
else
    error('mdemat:parabolic:TimeData','Time data requires an explicit callback (t,X).');
end
end
