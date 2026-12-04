function values=referenceValues(space,reference,nodesOrPlan,time,options)
%REFERENCEVALUES Physical reference samples, without fitting coefficients.
% A native callback uses d-by-nq-by-ne input and nv-by-nq-by-ne-by-nFields
% values. Compiled scalar callbacks retain fields-by-(nq*ne) input/output.
% Native default output is nv-by-nPoints-by-nFields; compiled default is the
% nFields-by-nPoints. An identified plan may replace numeric nodes.
arguments
    space (1,1) mdemat.common.fem.Space
    reference
    nodesOrPlan
    time = []
    options.valueLayout (1,1) string {mustBeMember(options.valueLayout,["auto","componentsFirst","fieldsFirst"])} = "auto"
    options.callbackLayout (1,1) string {mustBeMember(options.callbackLayout,["auto","componentsFirst","flat"])} = "auto"
end
if ~isempty(time)&&(~isnumeric(time)||~isreal(time)||~isscalar(time)||~isfinite(time))
    error('mdemat:fem:ReferenceTime','Reference time must be empty or a finite real scalar.');
end
if isstruct(nodesOrPlan)
    ids=mdemat.common.fem.internal.validateSamplingPlan(space,nodesOrPlan);nodes=nodesOrPlan.Nodes;X=nodesOrPlan.Coordinates;
else
    nodes=nodesOrPlan;ids=1:space.NMeshElements;
    if ~isnumeric(nodes)||~isreal(nodes)||size(nodes,1)~=space.NDims||any(~isfinite(nodes(:)))
        error('mdemat:analysis:InvalidSampling','Reference nodes have the wrong dimension or type.');
    end
    X=mdemat.common.fem.internal.samplingCoordinates(space,nodes,ids);
end
callback=reference;
if isa(reference,'function_handle')&&~isempty(time)
    arity=nargin(reference);
    if arity==2,callback=@(x)reference(x,time);
    elseif arity~=1,callback=@(x)reference(x,t=time);end
end
nq=size(nodes,2);ne=numel(ids);nv=space.Element.ValueShape;
callbackLayout=options.callbackLayout;
if callbackLayout=="auto"
    if isempty(space.Element.Recipe),callbackLayout="flat";else,callbackLayout="componentsFirst";end
end
if callbackLayout=="flat"
    sampled=isa(callback,'function_handle');
    if sampled,v=callback(X);else,v=callback;end
    if ~isnumeric(v)||any(~isfinite(v(:))),error('mdemat:fem:ReferenceShape','References must return finite numeric samples.');end
    np=size(X,2);
    if ~sampled
        if ~isvector(v)&&~isempty(v),error('mdemat:fem:ReferenceShape','Flat numeric references are scalar/vector constants.');end
        v=repmat(v(:),1,np);
    elseif isscalar(v)
        v=repmat(v,1,np);
    elseif np>0&&isvector(v)&&mod(numel(v),np)==0
        v=reshape(v,np,[]).';
    elseif size(v,2)~=np&&size(v,1)==np
        v=v.';
    end
    if size(v,2)~=size(X,2),error('mdemat:fem:ReferenceShape','Compiled reference values require fields-by-points samples.');end
    if mod(size(v,1),nv)~=0,error('mdemat:fem:ReferenceShape','Flat rows must identify physical-component/field pairs.');end
    nf=size(v,1)/nv;values=permute(reshape(v,nv,nf,nq*ne),[1,3,2]);
else
    V=mdemat.common.fem.internal.sourceValues(callback,reshape(X,space.NDims,nq,ne),nv);
    values=reshape(V,nv,nq*ne,size(V,4));
end
layout=options.valueLayout;
if layout=="auto"
    if isempty(space.Element.Recipe),layout="fieldsFirst";else,layout="componentsFirst";end
end
if layout=="fieldsFirst"
    if nv~=1,error('mdemat:fem:ReferenceShape','fieldsFirst is a scalar compatibility layout.');end
    values=reshape(values,nq*ne,[]).';
end
end
