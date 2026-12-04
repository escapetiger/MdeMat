classdef Bdf3Integrator < mdemat.common.dae.structured.BdfIntegrator
    % BDF3INTEGRATOR Third-order BDF integrator.
    %
    %   Bdf3Integrator implements three-step Backward Differentiation
    %   Formula (BDF) methods for solving ordinary differential equations
    %   of the form:
    %
    %   \f[
    %     \frac{\mathrm{d}(Mu)}{\mathrm{d}t} = Lu + S,
    %   \f]
    %
    %   where \f$M\f$ is a mass operator, \f$L\f$ is a linear operator, and
    %   \f$S\f$ is a source term.
    %
    %   Third-order SDIRK startup supplies the first two accepted states.
    %   Startup="legacy" selects BE/BDF2 startup; at fixed
    %   step size its initial errors generally limit global order to two.
    %
    % See also:
    %   mdemat.common.dae.structured.BdfIntegrator, mdemat.common.dae.structured.Bdf2Integrator
    
    properties (Constant)
        Order = 3 % Accuracy order
    end

    properties
        Startup (1, 1) string {mustBeMember(Startup, ["sdirk3", "legacy"])} = "sdirk3"
    end
    
    methods
        function set.Startup(obj,value)
            obj.assertConfigurationIdle();obj.Startup=value;
        end
        function obj = Bdf3Integrator(final)
            % BDF3INTEGRATOR Create a BDF3 integrator.
            %
            %   obj = Bdf3Integrator(final) creates a BDF3 integrator with
            %   the specified final time.

            arguments
                final {mustBeNumeric}
            end
            
            obj@mdemat.common.dae.structured.BdfIntegrator(3, final);
            obj.alpha = [-18/11, 9/11, -2/11];
            obj.beta = 6/11;
        end
        
    end

    methods (Access=protected)
        function obj = setCoefficients(obj, step)
            % SETCOEFFICIENTS Set BDF3 coefficients for variable step
            % sizes.
            %
            %   obj = setCoefficients(obj) computes the alpha and beta
            %   coefficients based on the current and previous step sizes.

            arguments
                obj mdemat.common.dae.structured.Bdf3Integrator
                step (1, 1) double {mustBeReal, mustBePositive, mustBeFinite} = obj.StepSize
            end
            
            order = min(obj.Time.Count, 3);
            [obj.alpha, obj.beta] = bdfCoefficients(step, obj.AcceptedStepSizes, order);
        end

    end

    methods (Access=protected)
        function value = computeStep(obj, options)
            % STEP Use an order-matched start before the multistep formula.
            arguments
                obj mdemat.common.dae.structured.Bdf3Integrator
                options.L = []
                options.F = []
                options.S = []
                options.M = []
                options.P = []
                options.A = []
                options.B = []
                options.C = []
                options.dt = []
                options.fn = []
            end
            if ~isempty(options.fn)
                value = options.fn(obj, options);
                return;
            end
            args = namedargs2cell(options);
            if obj.Startup == "legacy" || obj.Time.Count >= 3
                value = computeStep@mdemat.common.dae.structured.BdfIntegrator(obj, args{:});
                return;
            end
            obj.SolveReports = {};
            if isempty(options.dt), dt = obj.StepSize; else, dt = options.dt; end
            starter = obj.createStarter();
            starter.reset(linOpts=obj.stagePolicy(0));
            starter.NonlinearTolerance = obj.NonlinearTolerance;
            starter.NonlinearMaxIterations = obj.NonlinearMaxIterations;
            clock = mdemat.common.execution.timeData(obj.Time.Final, initial=obj.evaluationTime());
            starter.restoreTime(clock, zeros(1, starter.NSteps));
            stageGuard = starter.useStageTime(obj.evaluationTime()); %#ok<NASGU>
            starter.update(obj.U0{1});
            options.dt = dt;
            args = namedargs2cell(options);
            try
                value = starter.step(args{:});
            catch failure
                obj.SolveReports = starter.SolveReports;
                rethrow(failure);
            end
            obj.SolveReports = starter.SolveReports;
        end
    end
    methods (Access=protected)
        function workspace=captureMethodWorkspace(obj)
            parent=captureMethodWorkspace@mdemat.common.dae.structured.BdfIntegrator(obj);
            workspace=struct('Parent',parent,'Startup',obj.Startup);
        end
        function restoreMethodWorkspace(obj,workspace)
            obj.requireRuntimeFields(workspace,{'Parent','Startup'});
            if ~isstring(workspace.Startup)||~isscalar(workspace.Startup)||~ismember(workspace.Startup,["sdirk3","legacy"])
                error('mdemat:ode:RuntimeWorkspace','Invalid declared BDF3 startup.');
            end
            restoreMethodWorkspace@mdemat.common.dae.structured.BdfIntegrator(obj,workspace.Parent);
            obj.Startup=workspace.Startup;
        end
        function starter=createStarter(obj)
            starter=mdemat.common.dae.structured.Sdirk3Integrator([obj.Time.Initial,obj.Time.Final]);
        end
    end
end
