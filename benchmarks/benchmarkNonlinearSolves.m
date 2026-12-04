function study = benchmarkNonlinearSolves(options)
%BENCHMARKNONLINEARSOLVES Repeated, independently validated nonlinear solves.
%   Uses a fixed 60-node sparse manufactured root and compares direct Newton,
%   analytic-Jv Newton-Krylov, default finite-difference Newton-Krylov and a
%   fixed right-preconditioned solve. Each mode has an untimed oracle run and
%   at least one warmup before three or more measured repetitions.
%
%   TotalSeconds includes per-call validation, Jacobian/factor/preconditioner
%   setup, all outer/inner work and true-residual checks. Oracle and process
%   memory sampling run outside timing. PreconditionerSetupSeconds measures
%   the explicitly timed decomposition callback only; direct factor setup is
%   included in total time and is not separately observable through this API.
%   All callbacks are counted, without per-matvec tic/toc instrumentation.
%   Memory snapshots are before/after process observations, never a peak.
%   Visible budgets and named input storage are distinct from those snapshots.
%   No hardware-dependent timing assertion or general speed claim is made.
arguments
    options.warmup (1,1) double {mustBeInteger,mustBeFinite,mustBePositive} = 1
    options.repetitions (1,1) double {mustBeInteger,mustBeFinite, ...
        mustBeGreaterThanOrEqual(options.repetitions,3)} = 3
    options.maxJacobianBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 268435456
    options.maxKrylovBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 268435456
end
setupClock = tic;
n = 60; e = ones(n,1);
A = spdiags([-e,3*e,-e],-1:1,n,n);
answer = sin((1:n)'*pi/(n+1));
source = A*answer+.1*answer.^3;
initial = zeros(n,1);
problemSetupSeconds = toc(setupClock);
inputStorage = whos('A','answer','source','initial');
inputBytes = sum([inputStorage.bytes]);
names = ["direct-newton","analytic-jv-newton-krylov", ...
    "default-fd-newton-krylov","fixed-right-newton-krylov"];
linearOptions = struct('tol',1e-8,'maxIt',120,'restart',30);
residualTolerance = 1e-10;
solutionTolerance = 1e-9;
validation = cell(1,numel(names));
for mode = 1:numel(names)
    [value,result,sample] = execute(mode);
    verify(value,result,sample);
    validation{mode} = struct('Mode',char(names(mode)), ...
        'ResidualNorm',norm(A*value+.1*value.^3-source), ...
        'SolutionErrorInf',norm(value-answer,Inf),'Converged',result.converged);
    for warm = 1:options.warmup
        [value,result,sample] = execute(mode);
        verify(value,result,sample);
    end
end
samples = cell(options.repetitions,numel(names));
seconds = zeros(options.repetitions,numel(names));
for repetition = 1:options.repetitions
    % Rotate deterministic order to avoid always timing one mode first.
    order = mod((0:numel(names)-1)+repetition-1,numel(names))+1;
    for mode = order
        before = mdemat.utils.analyze.memorySnapshot();
        [value,result,sample] = execute(mode);
        after = mdemat.utils.analyze.memorySnapshot();
        verify(value,result,sample);
        sample.Repetition = repetition;
        sample.Mode = char(names(mode));
        sample.ResidualNorm = norm(A*value+.1*value.^3-source);
        sample.SolutionErrorInf = norm(value-answer,Inf);
        sample.MemoryBefore = before;
        sample.MemoryAfter = after;
        sample.MemoryDeltaBytes = after.Bytes-before.Bytes;
        samples{repetition,mode} = sample;
        seconds(repetition,mode) = sample.TotalSeconds;
    end
end
study = struct('Schema','mdemat.benchmarkNonlinearSolves','Version',1, ...
    'ExecutionStatus','COMPLETED','Options',options,'Modes',names, ...
    'Problem',struct('Nodes',n,'MatrixNnz',nnz(A),'InitialCondition','zero', ...
        'Equation','A*x + 0.1*x.^3 - source = 0', ...
        'KnownRoot','sin((1:60)''*pi/61)','FloatingClass','double', ...
        'ResidualTolerance',residualTolerance,'SolutionToleranceInf',solutionTolerance, ...
        'KrylovOptions',linearOptions,'ProblemSetupSeconds',problemSetupSeconds, ...
        'NamedInputBytes',inputBytes,'InputStorage',{inputStorage}), ...
    'UntimedValidation',[validation{:}], ...
    'Samples',{samples},'Seconds',seconds,'MedianSeconds',median(seconds,1), ...
    'MinimumSeconds',min(seconds,[],1),'MaximumSeconds',max(seconds,[],1), ...
    'PairedDifferenceFromDirectSeconds',seconds(:,2:end)-seconds(:,1), ...
    'Environment',mdemat.utils.environment.describe(), ...
    'TimingScope','Warmed complete solver calls; oracle and memory sampling excluded', ...
    'SetupScope','Problem construction outside solve; right-factor callback timed inside solve; direct factor setup included only in total', ...
    'MemoryScope','Named-array bytes and configured visible budgets; process snapshots are not peak or exclusive allocations', ...
    'PerformanceClaims','Descriptive workload comparison without universal ranking or a hardware acceptance threshold');

    function [value,result,sample] = execute(mode)
        fCalls = 0; jCalls = 0; jvCalls = 0; setupCalls = 0; setupSeconds = 0;
        common = {'fTol',residualTolerance,'xTol',0,'maxIter',30, ...
            'maxJacobianBytes',options.maxJacobianBytes};
        clock = tic;
        switch mode
            case 1
                [value,result] = mdemat.common.optimize.solveNewton(@evaluate,initial, ...
                    common{:},jacFun=@jacobian,krylovOpts=struct('tol',linearOptions.tol,'absoluteTolerance',0));
            case 2
                [value,result] = mdemat.common.optimize.solveNewtonKrylov(@evaluate,initial, ...
                    common{:},jvFun=@jv,krylovOpts=linearOptions,maxKrylovBytes=options.maxKrylovBytes);
            case 3
                [value,result] = mdemat.common.optimize.solveNewtonKrylov(@evaluate,initial,common{:}, ...
                    krylovOpts=linearOptions,maxKrylovBytes=options.maxKrylovBytes);
            case 4
                policy = struct('side',"right",'setup',@prepare,'update',"once");
                [value,result] = mdemat.common.optimize.solvePreconditionedNewtonKrylov(@evaluate,initial, ...
                    common{:},jvFun=@jv,preconditioner=policy, ...
                    krylovOpts=linearOptions,maxKrylovBytes=options.maxKrylovBytes);
        end
        elapsed = toc(clock);
        sample = struct('TotalSeconds',elapsed,'PreconditionerSetupSeconds',setupSeconds, ...
            'DirectFactorSetupSeconds',NaN,'FunctionEvaluations',fCalls, ...
            'JacobianEvaluations',jCalls,'AnalyticJvEvaluations',jvCalls, ...
            'AllModelJvEvaluations',result.jvEvaluations,'PreconditionerSetups',setupCalls, ...
            'PreconditionerApplications',result.preconditionerApplications, ...
            'OuterIterations',result.outerIterations,'InnerIterations',result.innerIterations, ...
            'InnerIterationCountKind',result.innerIterationCountKind, ...
            'OperatorApplications',result.operatorApplications, ...
            'VisibleJacobianBytes',result.estimatedJacobianBytes, ...
            'ConfiguredJacobianBudgetBytes',options.maxJacobianBytes, ...
            'ConfiguredKrylovBudgetBytes',options.maxKrylovBytes, ...
            'DifferenceSchemesUsed',result.differenceSchemesUsed, ...
            'Converged',result.converged,'TerminationReason',result.terminationReason);
        function residual = evaluate(point)
            fCalls = fCalls+1;
            residual = A*point+.1*point.^3-source;
        end
        function matrix = jacobian(point)
            jCalls = jCalls+1;
            matrix = A+spdiags(.3*point.^2,0,n,n);
        end
        function product = jv(direction,point,~)
            jvCalls = jvCalls+1;
            product = A*direction+.3*point.^2.*direction;
        end
        function [prepared,state] = prepare(~,~)
            setupCalls = setupCalls+1; token = tic;
            factor = decomposition(A);
            setupSeconds = setupSeconds+toc(token);
            prepared = struct('left',[],'right',factor); state = [];
        end
    end
    function verify(value,result,sample)
        trueResidual = norm(A*value+.1*value.^3-source);
        errorNorm = norm(value-answer,Inf);
        assert(result.converged && trueResidual <= residualTolerance && errorNorm <= solutionTolerance, ...
            'mdemat:benchmark:NonlinearOracle','A nonlinear mode failed the independent manufactured-root oracle.');
        assert(result.functionEvaluations == sample.FunctionEvaluations && ...
            result.jacobianEvaluations == sample.JacobianEvaluations && ...
            result.preconditionerSetups == sample.PreconditionerSetups, ...
            'mdemat:benchmark:NonlinearCount','Reported callback counts disagree with actual callback instrumentation.');
    end
end
