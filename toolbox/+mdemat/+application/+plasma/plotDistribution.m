function fields = plotDistribution(state, plan, components, velocityBounds, options)
%PLOTDISTRIBUTION Reconstruct physical f(x,v) as a scalar phase-space view.
%   F includes the model's Hermite basis and (for AP) sqrtRhoInf scaling.
%   Distance explicitly denotes f-f_equilibrium. Tools receive no State.
%   A supplied reference uses aligned Cartesian point pairs f(x,v), f(x,v,t)
%   or f(x,v,varargin) with named t, returning one scalar per pair.
arguments
    state mdemat.custom.execution.KineticState
    plan (1,1) struct
    components (1,1) struct
    velocityBounds (1,2) double {mustBeFinite}
    options.reference = []
    options.time = []
end
fields=struct();
requestedF=isfield(components,'F')&&~isempty(components.F);
requestedDistance=isfield(components,'Distance')&&~isempty(components.Distance);
if ~requestedF && ~requestedDistance,return;end
if state.XDisc.NDims~=1
    error('mdemat:plasma:plotDistribution:Geometry','Phase-space display requires one spatial dimension.');
end
if isfield(plan,'Axes')
    spatialAxis = plan.Axes{1};permutation = plan.Permutation;
else
    % Closed display cells carry independent DG endpoint traces. Their
    % repeated x coordinates are a point layout, not a monotone tensor axis.
    spatialAxis=plan.Coordinates(1,:);permutation=1:numel(spatialAxis);
end
velocity=linspace(velocityBounds(1),velocityBounds(2),512);
if isempty(options.reference)
    values=state.distribution(plan.Nodes,velocity);
    values=values(permutation,:);
else
    x=spatialAxis;[X,V]=ndgrid(x,velocity);
    raw=mdemat.application.plasma.referenceDistribution( ...
        options.reference,X(:).',V(:).',options.time);
    values=reshape(raw,size(X));
end
if isfield(plan,'Axes')
    geometry=struct('axes',{{spatialAxis,velocity}});
else
    nx=numel(spatialAxis);nv=numel(velocity);
    geometry=struct('coordinates',[repmat(spatialAxis,1,nv);repelem(velocity,nx)]);
    if isfield(plan,'Connectivity')&&~isempty(plan.Connectivity)
        % Extrude each actual spatial cell segment through the velocity
        % intervals. Faces never join the two sides of a DG interface.
        edges=plan.Connectivity;
        assert(size(edges,2)==2,'mdemat:plasma:plotDistribution:Connectivity', ...
            'A one-dimensional spatial display must supply segment connectivity.');
        offsets=repelem((0:nv-2).'*nx,size(edges,1));
        lower=repmat(edges,nv-1,1)+offsets;
        geometry.connectivity=[lower,lower(:,[2,1])+nx];
    end
    if isfield(plan,'PointElementIds'),geometry.elementIds=repmat(plan.PointElementIds,1,nv);end
end
geometryArguments=namedargs2cell(geometry);
if requestedF
    fields.F=mdemat.data.sample.fieldSamples(reshape(values,1,[]),1,geometryArguments{:});
end
if requestedDistance
    if ~ismethod(state,'equilibrium')
        error('mdemat:plasma:plotDistribution:Equilibrium','This model does not supply an equilibrium.');
    end
    equilibrium=state.equilibrium(plan.Nodes,velocity);
    equilibrium=equilibrium(permutation,:);
    fields.Distance=mdemat.data.sample.fieldSamples(reshape(values-equilibrium,1,[]),1,geometryArguments{:});
end
end
