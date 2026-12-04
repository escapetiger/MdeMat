classdef FixedPointSolver < handle
    %FIXEDPOINTSOLVER x=G(x), with genuine residual G(x)-x and relaxed updates.
    % This independent family has no meaningless Jacobian or Krylov state.
    properties (SetAccess=private)
        Options (1,1) struct
        Solution=[]
        Residual=[]
        Report (1,1) struct=struct()
        Status (1,1) string="READY"
    end
    properties (Access=private)
        Running (1,1) logical=false
    end
    methods
        function obj=FixedPointSolver(varargin)
            [obj.Options,linear]=rootPatch(varargin{:});
            if ~isempty(linear),error('mdemat:optimize:OptionNotApplicable','Fixed-point iteration does not use a linear solver.');end
        end
    end
    methods (Sealed)
        function [solution,report]=solve(obj,callback,initial)
            obj.assertIdle();obj.clearRun();obj.Running=true;obj.Status="RUNNING";guard=onCleanup(@()obj.endRun());
            try
                [solution,report]=obj.solveProblem(callback,initial);obj.Solution=solution;obj.Report=report;
                if report.converged,obj.Status="CONVERGED";else,obj.Status="NOT_CONVERGED";end
            catch failure
                obj.Status="FAILED";obj.Report.converged=false;obj.Report.terminationReason='exception';
                obj.Report.Error=struct('Identifier',failure.identifier,'Message',failure.message);rethrow(failure);
            end
        end
    end
    methods
        function reset(obj),obj.assertIdle();obj.clearRun();end
        function value=identity(obj),value=rootIdentityData(obj.methodIdentity());end
        function record=descriptor(obj),record=mdemat.common.optimize.describeSolver(obj);end
        function candidate=cloneConfiguration(obj)
            obj.assertIdle();candidate=obj.createCopy();
            if ~strcmp(class(candidate),class(obj))||~isequaln(candidate.identity(),obj.identity())
                error('mdemat:optimize:PolicyIdentity','A copy must retain exact fixed-point method and parameters.');
            end
        end
    end
    methods (Access=protected)
        function value=methodIdentity(obj)
            value=struct('Class',class(obj),'Method',"fixedPoint",'Version',1,'Options',obj.Options);
        end
        function candidate=createCopy(obj),candidate=mdemat.common.optimize.FixedPointSolver(obj.Options);end
        function update=computeUpdate(~,~,residual,~),update=residual;end
        function [candidate,F,accepted,reason,trials]=searchTrial(~,varargin)
            [candidate,F,accepted,reason,trials]=rootLineSearch(varargin{:});
        end
        function afterAccepted(~,~,~,~)
        end
        function [x,stats]=solveProblem(obj,mapping,initial)
            if ~isa(mapping,'function_handle') || ~isscalar(mapping)
                error('mdemat:optimize:Callback','G must be a scalar function handle.');
            end
            options = rootOptions("fixedPoint",initial,obj.Options);
            options.relaxationMode = true;
            x = initial(:);
            functionCalls = 0;
            F = evaluate(x);
            if ~allfinite(F), error('mdemat:optimize:Residual','The initial fixed-point residual must be finite.'); end
            stats = rootStats("fixedPoint",F,options);obj.commitAccepted(x,F,stats);
            logR = rootLogNorm(F,options.residualScale);
            initialLogR = logR;
            reason = "maxIterations";
            growing = 0;
            if rootConverged(F,logR,initialLogR,options), reason = "converged";
            else
                for iteration = 1:options.maxIter
                    update=obj.computeUpdate(x,F,options);
                    if ~isfloat(update)||~isequal(size(update),size(x))||~strcmp(class(update),class(x))||~allfinite(update)
                        error('mdemat:optimize:DirectionShape','The fixed-point update must be a finite matching column.');
                    end
                    [candidate,candidateF,accepted,failure,trials] = obj.searchTrial(@evaluate,x,F,update,options,logR,NaN);
                    stats.lineSearchTrials = stats.lineSearchTrials+trials;
                    if ~accepted, reason = failure; break; end
                    if ~isfloat(candidate)||~isequal(size(candidate),size(x))||~strcmp(class(candidate),class(x))||~allfinite(candidate)|| ...
                            ~isfloat(candidateF)||~isequal(size(candidateF),size(F))||~strcmp(class(candidateF),class(F))||~allfinite(candidateF)
                        error('mdemat:optimize:TrialShape','An accepted trial must preserve finite point/residual axes and class.');
                    end
                    step = candidate-x; x = candidate; F = candidateF;
                    stats = rootSample(stats,F,step,options);
                    stats.functionEvaluations=functionCalls;obj.commitAccepted(x,F,stats);obj.afterAccepted(x,F,stats);
                    nextLogR = rootLogNorm(F,options.residualScale);
                    if rootConverged(F,nextLogR,initialLogR,options), reason = "converged"; break; end
                    if stalled(step,x,options), reason = "stagnation"; break; end
                    if nextLogR > logR+log(options.divergenceFactor), growing = growing+1; else, growing = 0; end
                    if growing >= options.divergenceIterations, reason = "divergence"; break; end
                    logR = nextLogR;
                end
            end
            stats.functionEvaluations = functionCalls;
            stats = rootFinish(stats,reason);

                function residual = evaluate(point)
                    functionCalls = functionCalls+1;
                    value = mapping(point);
                    if ~isfloat(value) || ~isequal(size(value),size(point))
                        error('mdemat:optimize:ResidualShape','G must return a matching floating column.');
                    end
                    if ~strcmp(class(value),class(point))
                        error('mdemat:optimize:NumericClass','G must preserve the input floating class.');
                    end
                    residual = value-point;
                end
        end
    end
    methods (Access=private)
        function assertIdle(obj)
            if obj.Running,error('mdemat:optimize:ReentrantSolve','An active fixed-point solve cannot overlap or reset.');end
        end
        function endRun(obj),obj.Running=false;end
        function clearRun(obj),obj.Solution=[];obj.Residual=[];obj.Report=struct();obj.Status="READY";end
        function commitAccepted(obj,x,F,stats),obj.Solution=x;obj.Residual=F;obj.Report=stats;end
    end
end

function value = stalled(step,point,options)
threshold = logAdd(log(options.xTol),log(options.stepRelativeTolerance)+max(0,rootLogNorm(point,options.variableScale)));
value = all(step == 0) || rootLogNorm(step,options.variableScale) <= threshold;
end

function value = logAdd(a,b)
maximum = max(a,b); value = maximum;
if maximum ~= -Inf, value = maximum+log(exp(a-maximum)+exp(b-maximum)); end
end
