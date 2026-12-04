function stepper = composeFlows(flows, options)
%COMPOSEFLOWS Bind actual Lie/Strang mathematics to bounded execution resources.
%   S=composeFlows({S1,S2},method="strang") returns an evolve-compatible stepper.
%   Every flow uses Advance(problem,state,[tBegin,tEnd],work). Lie applies each
%   flow on [a,b]. Strang applies the first factors on [a,mid], the last on
%   [a,b], then the first factors in reverse order on [mid,b]. Mathematical
%   second order requires appropriate subflow accuracy; a BE factor is not an
%   exact flow. Stateful multistep methods cannot be freely restarted as flows.
%   Declared factor workspaces must not share handle identities. This cannot
%   detect arbitrary side effects captured by user function closures.
%   Subflows own Prepare/Advance/Capture/Release. Finish and shared-state
%   CaptureState/RestoreState belong to the resulting outer process instead;
%   these hooks are rejected on factors rather than silently discarded.
%   A factor with Release must explicitly capture independent method memory
%   or declare WorkValueSafe before the composition exposes continuation.
arguments
    flows (1,:) cell
    options.method (1,1) string {mustBeMember(options.method,["","lie","strang"])} = ""
    options.algorithm = []
end
if isempty(flows),error('mdemat:execution:EmptyFlows','At least one explicit subflow is required.');end
actualFactors=flows;
for k=1:numel(flows)
    if isobject(flows{k})&&isscalar(flows{k})&&ismethod(flows{k},'applySubflow')
        factor=flows{k};flows{k}=struct();
        if ismethod(factor,'captureSubflow')
            flows{k}.Capture=@(work)factor.captureSubflow(work);
        end
    end
end
algorithm=options.algorithm;
if isempty(algorithm)
    if options.method=="lie",algorithm=mdemat.common.splitting.LieTrotterIntegrator(factors=actualFactors);
    else,algorithm=mdemat.common.splitting.StrangIntegrator(factors=actualFactors);end
elseif ~isa(algorithm,'mdemat.common.splitting.SeparableIntegrator')|| ...
        ~isequaln(algorithm.Factors,actualFactors)||options.method~=""
    error('mdemat:execution:FlowAlgorithm','Supply the actual composition with matching factors; omit the method selector.');
end
stepper=mdemat.common.execution.flowProcess(flows, ...
    @(problem,value,ends,work)algorithm.composeCandidate(problem,value,ends(1),diff(ends),work));
end
