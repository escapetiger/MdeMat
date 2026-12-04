function elements=validateSamplingPlan(space,plan)
% Mutable sampling records are checked against exact owner and rule identity.
required={'Nodes','Coordinates','Elements','ElementCount','Identity','ReferenceWeights'};
if ~all(isfield(plan,required))||~isnumeric(plan.Nodes)||~isreal(plan.Nodes)|| ...
        ~ismatrix(plan.Nodes)||size(plan.Nodes,1)~=space.NDims||any(~isfinite(plan.Nodes(:)))|| ...
        ~isstruct(plan.Identity)||~isscalar(plan.Identity)||~isfield(plan.Identity,'RuleKind')
    error('mdemat:analysis:InvalidSampling','Supply a sampling plan constructed for this space.');
end
elements=reshape(plan.Elements,1,[]);
space.dofIndices(elements);
identity=mdemat.common.fem.internal.samplingIdentity(space,plan.Nodes,plan.ReferenceWeights,plan.Identity.RuleKind,elements);
if ~isequal(identity,plan.Identity)||~isequal(plan.ElementCount,numel(elements))|| ...
        ~isnumeric(plan.Coordinates)||~isequal(size(plan.Coordinates),[space.NDims,size(plan.Nodes,2)*numel(elements)])
    error('mdemat:analysis:SamplingIdentity','Sampling space, mesh, element, selection or rule identity changed.');
end
expected=mdemat.common.fem.internal.samplingCoordinates(space,plan.Nodes,elements);
if ~isequal(expected,plan.Coordinates)
    error('mdemat:analysis:SamplingIdentity','Physical sample coordinates changed after plan construction.');
end
if isfield(plan,'Weights')&&~isempty(plan.ReferenceWeights)
    w=zeros(numel(plan.ReferenceWeights),numel(elements));
    for k=1:numel(elements),g=space.cellGeometry(elements(k));w(:,k)=plan.ReferenceWeights(:)*abs(g.Determinant);end
    if ~isequal(reshape(w,1,[]),plan.Weights)
        error('mdemat:analysis:SamplingIdentity','Physical sample weights changed after plan construction.');
    end
end
end
