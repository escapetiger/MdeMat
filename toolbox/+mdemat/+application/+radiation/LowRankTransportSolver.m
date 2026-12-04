classdef LowRankTransportSolver < handle
    %LOWRANKTRANSPORTSOLVER Separated periodic slab transport/scattering model.
    %   The actual time method owns rank evolution. This model retains sparse
    %   spatial differences and diagonal/rank-one velocity actions throughout.
    properties (SetAccess=private)
        Domain
        Scattering
        Integrator
        Solution = struct()
        Report = struct()
        Status = "READY"
    end
    properties (Access=private)
        Policy
        Running = false
        OwnsDefaultIntegrator (1,1) logical
        IntegratorBinding = struct()
    end
    methods
        function obj=LowRankTransportSolver(options)
            arguments
                options.Domain (1,2) double {mustBeFinite} = [0,1]
                options.Scattering (1,1) double {mustBeFinite,mustBeNonnegative} = 0
                options.Method (1,1) string {mustBeMember(options.Method,["fixed","adaptive"])} = "adaptive"
                options.RelativeTolerance (1,1) double {mustBeFinite,mustBeNonnegative} = 1e-8
                options.MaxRank (1,1) double {mustBeFinite,mustBePositive,mustBeInteger} = intmax('int32')
                options.PreserveMass (1,1) logical = true
                options.integrator = []
            end
            obj.Domain=options.Domain;obj.Scattering=options.Scattering;
            obj.Policy=options;obj.Integrator=options.integrator;
            obj.OwnsDefaultIntegrator=isempty(options.integrator);
            if ~isempty(obj.Integrator)&&~isa(obj.Integrator,'mdemat.common.lowrank.LowRankIntegrator')
                error('mdemat:radiation:Integrator','Provide an actual low-rank time method.');
            end
        end
    end
    methods (Sealed)
        function [solution,report]=solve(obj,initial,velocities,weights,interval,step)
            arguments
                obj
                initial (1,1) mdemat.data.lowrank.MatrixFactors
                velocities (1,:) double {mustBeFinite,mustBeReal}
                weights (:,1) double {mustBeFinite,mustBePositive,mustBeReal}
                interval (1,2) double {mustBeFinite}
                step (1,1) double {mustBePositive,mustBeFinite}
            end
            if obj.Running,error('mdemat:radiation:Running','This model owner is already running.');end
            obj.Running=true;guard=onCleanup(@()obj.endRun());obj.Status="RUNNING";obj.Solution=struct();obj.Report=struct();
            try
                shape = initial.Shape;
                nx = shape(1); nv = shape(2);
                if nx < 3 || numel(velocities) ~= nv || numel(weights) ~= nv || ...
                        obj.Domain(2) <= obj.Domain(1) || interval(2) < interval(1)
                    error('mdemat:radiation:TransportShape', 'Require matching velocity axes, ordered domain/time and at least three cells.');
                end
                h = diff(obj.Domain)/nx;
                Mx = h*speye(nx); Mv = spdiags(weights, 0, nv, nv);
                if ~isequal(initial.Axes, ["x", "v"]) || ...
                        ~isequal(initial.LeftMetric, Mx) || ~isequal(initial.RightMetric, Mv)
                    error('mdemat:radiation:TransportMetric', 'Factors must declare cell-volume and velocity quadrature metrics.');
                end
                binding=struct('Shape',shape,'Domain',obj.Domain,'Weights',weights, ...
                    'Parameters',obj.integratorParameters());
                integrator=obj.Integrator;
                if obj.OwnsDefaultIntegrator && ...
                        (isempty(integrator)||~isequaln(binding,obj.IntegratorBinding))
                    integrator=obj.createIntegrator(initial,weights);
                end
                if ~isscalar(integrator)||~isa(integrator,'mdemat.common.lowrank.LowRankIntegrator')
                    error('mdemat:radiation:Integrator','The factory must return one actual low-rank method.');
                end
                if isa(integrator,'mdemat.common.lowrank.EulerRetractionIntegrator') && ...
                        integrator.PreserveMoment && ...
                        (~isequal(integrator.LeftMoment,h*ones(nx,1))|| ...
                         ~isequal(integrator.RightMoment,weights))
                    error('mdemat:radiation:IntegratorBinding', ...
                        'The injected moment-preserving method must represent this problem''s physical mass.');
                end
                if isa(integrator,'mdemat.common.lowrank.EulerRetractionIntegrator') && step*(max(abs(velocities))/h+obj.Scattering) > 1+10*eps
                    error('mdemat:radiation:ExplicitStep', 'The explicit transport/scattering step exceeds its monotonicity bound.');
                end
                [left,right]=obj.buildSeparatedOperator(nx,velocities,weights,h);
                rhs=@(~,F)mdemat.common.lowrank.applySeparated(left,right,F);
                started=tic;
                [field,evolution]=integrator.solve(rhs,initial,interval,dt=step);
                duration = toc(started);
                solution = struct('Field', field, 'Time', integrator.Time, ...
                    'CellCenters', obj.Domain(1)+((1:nx)-0.5)*h, ...
                    'Velocities', velocities, 'VelocityWeights', weights);
                report = struct('Status', 'COMPLETED', 'Assessment', 'UNVERIFIED', ...
                    'SpatialOrder', 1, 'Evolution', evolution, 'Duration', duration, ...
                    'InitialMass', mass(initial, weights, h), 'FinalMass', mass(field, weights, h), ...
                    'DenseEntries', prod(shape), 'FactorEntries', field.StoredEntries, ...
                    'PositivityGuaranteedAfterCompression', false);
                if any(~isfinite(field.S),'all'),error('mdemat:radiation:Candidate','Nonfinite low-rank candidate.');end
                report.Algorithm=class(obj);report.TimeMethod=class(integrator);
                % Publish a newly bound default method only after a successful
                % solve. An incompatible request never replaces a valid owner.
                obj.Integrator=integrator;obj.IntegratorBinding=binding;
                obj.Solution=solution;obj.Report=report;obj.Status="COMPLETED";
            catch failure
                obj.Status="FAILED";obj.Report=struct('Status','FAILED','ErrorIdentifier',failure.identifier,'ErrorMessage',failure.message);rethrow(failure);
            end
            clear guard
        end
    end
    methods (Access=protected)
        function parameters=integratorParameters(~)
            % Derived factory parameters that affect the retained time method.
            parameters=struct();
        end
        function method=createIntegrator(obj,initial,weights)
            if obj.Policy.Method=="fixed"
                method=mdemat.common.lowrank.KslIntegrator();
            else
                h=diff(obj.Domain)/initial.Shape(1);
                method=mdemat.common.lowrank.EulerRetractionIntegrator( ...
                    relativeTolerance=obj.Policy.RelativeTolerance,maxRank=min(obj.Policy.MaxRank,min(initial.Shape)), ...
                    leftMoment=h*ones(initial.Shape(1),1),rightMoment=weights,preserveMoment=obj.Policy.PreserveMass);
            end
        end
        function [left,right]=buildSeparatedOperator(obj,nx,velocities,weights,h)
            nv=numel(velocities);
            rows = (1:nx)';
            back = (speye(nx)-sparse(rows, mod(rows-2, nx)+1, 1, nx, nx))/h;
            forward = (sparse(rows, mod(rows, nx)+1, 1, nx, nx)-speye(nx))/h;
            left = {-back, -forward, obj.Scattering*speye(nx)};
            % Velocity actions retain diagonal/rank-one structure: no nv-by-nv dense
            % scattering matrix is needed when the evolving field is already factored.
            right = {spdiags(max(velocities(:),0),0,nv,nv), ...
                spdiags(min(velocities(:),0),0,nv,nv), ...
                @(V) ones(nv,1)*((weights.'*V)/sum(weights))-V};
            
        end
    end
    methods (Access=private)
        function endRun(obj),obj.Running=false;end
    end
end
function value=mass(F,w,h)
value=h*(sum(F.U,1)*F.S*(F.V'*w));
end
