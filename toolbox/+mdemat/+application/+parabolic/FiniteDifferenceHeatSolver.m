classdef FiniteDifferenceHeatSolver < mdemat.application.FiniteDifferenceSolver
    %FINITEDIFFERENCEHEATSOLVER Concrete nodal difference PDE method with actual numerical stages.
    % See the original solveFiniteDifference* convenience API for field layout,
    % boundary and equation conventions. All caches belong to the actual method.
    properties (Dependent,SetAccess=private)
        Time
        ReducedState
    end
    properties (Access=private)
        TimeIntegrator = []
    end
    methods
        function obj=FiniteDifferenceHeatSolver(grid,varargin)
            obj@mdemat.application.FiniteDifferenceSolver(grid,varargin{:});
        end
        function value=get.Time(obj)
            value=[];
            if ~isempty(obj.TimeIntegrator)
                value=obj.TimeIntegrator.Time;
            elseif isfield(obj.Solution,'Time')
                value=obj.Solution.Time;
            end
        end
        function value=get.ReducedState(obj)
            value=[];if ~isempty(obj.TimeIntegrator),value=obj.TimeIntegrator.State;end
        end
    end
    methods (Sealed)
        function [solution,report]=solve(obj,initial,finalTime,boundaries,options)
            arguments
                obj
                initial (:,:) double {mustBeFinite}
                finalTime (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
                boundaries (1,:) struct = struct('Axis',{},'Side',{},'Alpha',{},'Beta',{},'Values',{})
                options.kappa (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1
                options.forcing (:,:) double {mustBeFinite} = zeros(size(initial))
                options.periodic (1,:) logical = false
                options.widths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 3
                options.boundaryWidths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
                options.dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = finalTime/100
                options.method (1,1) string = "be"
                options.integrator = []
                options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
                options.observer = []
                options.stop = []
                options.maxAcceptedSteps (1,1) double = Inf
                options.polynomialDegree (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 2
                options.neighborCount (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
                options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
            end
            obj.beginSolve();guard=onCleanup(@()obj.endSolve()); %#ok<NASGU>
            try
                [solution,report]=obj.solveProblem(obj.Grid,initial,finalTime,boundaries,options);
                [solution,report]=obj.publish(solution,report);
            catch failure
                obj.failSolve(failure);rethrow(failure);
            end
        end
    end
    methods (Access=protected)
        function [solution,report]=solveProblem(obj,grid,initial,finalTime,boundaries,options)
            operator=obj.prepareSpatial(options);plan=operator.Plan;
            A=obj.assembleDifferentialOperator(operator,options.kappa);
            if size(initial,1)~=size(A,1)||~isequal(size(initial),size(options.forcing))
                error('mdemat:fdm:Shape','Initial and forcing fields must match Grid sampling.');
            end
            constraints=obj.assembleBoundary(plan,boundaries,{},options.maxBytes);
            if isempty(boundaries),constraints.Values=zeros(0,size(initial,2));constraints.FixedValues=zeros(0,size(initial,2));end
            [A,b,recovery]=obj.reduceBoundary(A,options.forcing,constraints,maxBytes=options.maxBytes);
            if norm(initial(recovery.FixedIndices,:)-constraints.FixedValues,'fro')>1e-12*max(1,norm(initial,'fro'))
                error('mdemat:fdm:InitialBoundary','Initial values violate the declared static Dirichlet data.');
            end
            values=initial(recovery.FreeIndices,:);
            if isempty(values)
                execution=struct('Status','COMPLETED','FinalTime',finalTime,'AcceptedSteps',0);
            else
                problem=struct('Linear',-A,'Source',b,'Method',options.method);
                if isempty(options.integrator)
                    integrator=obj.createIntegrator(options.method);
                elseif isa(options.integrator,'mdemat.common.ode.OdeIntegrator')&&isscalar(options.integrator)
                    integrator=options.integrator;options.method=integrator.Method;
                else
                    error('mdemat:parabolic:Integrator','Heat evolution requires an ordinary ODE method object.');
                end
                obj.TimeIntegrator=integrator;
                problem.Method=integrator.Method;
                sample=[];observer=[];
                if ~isempty(mdemat.common.execution.currentControl())||~isempty(options.observer)
                    sample=@physicalSample;observer=@observe;
                end
                [values,execution]=integrator.solve(problem,values,[0,finalTime],dt=options.dt, ...
                    runtime=options.runtime,observer=observer,sample=sample,stop=options.stop, ...
                    maxAcceptedSteps=options.maxAcceptedSteps);
            end
            fullValues=obj.recoverFields(values,recovery,constraints,size(initial,2));
            solution=struct('Grid',grid,'Location',plan.Location,'Periodic',plan.Periodic, ...
                'Time',execution.FinalTime,'Values',fullValues);
            report=struct('Converged',strcmp(execution.Status,'COMPLETED'),'Steps',execution.AcceptedSteps, ...
                'FinalTime',execution.FinalTime,'Method',options.method,'Execution',execution, ...
                'ConvergenceScope','Accepted temporal stages; spatial/time accuracy requires independent assessment', ...
                'BoundaryResidualNorm',norm(constraints.Matrix*fullValues-constraints.Values,'fro'));
            function value=physicalSample(~,reduced,time)
                physical=obj.recoverFields(reduced,recovery,constraints,size(initial,2));
                value=struct('Grid',grid,'Location',plan.Location,'Periodic',plan.Periodic, ...
                    'Time',time,'Values',physical);
                if isfield(plan,'Points'),value.Coordinates=plan.Points;end
            end
            function observe(event,payload)
                control=mdemat.common.execution.currentControl();
                if ~isempty(control)&&~isempty(payload)&&strcmp(event.Kind,'prepared')
                    control.addVisualization('InterpolationPolicy',"linearSamples");
                    control.prepareObservation(payload,event);
                elseif ~isempty(control)&&~isempty(payload),control.replaceSnapshot(payload,event);end
                if ~isempty(options.observer),options.observer(event,payload);end
            end
        end
        function integrator=createIntegrator(~,method)
            integrator=mdemat.common.ode.createIntegrator(method);
        end
        function resetMethodState(obj),obj.TimeIntegrator=[];end
    end
end
