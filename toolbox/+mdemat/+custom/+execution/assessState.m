function observations = assessState(scheme, state, coarse, time)
%ASSESSSTATE Sample declared fields, then call numeric assessment functions.
%   Field names identify the measured DOF quantities. In particular D denotes
%   Hermite coefficients, not a silently reconstructed distribution F. Mode
%   padding requires matching basis identity/normalization. The sequence
%   reduction is the component two-norm AFTER the chosen spatial norm.
arguments
    scheme mdemat.custom.execution.Scheme
    state mdemat.custom.execution.SpatialState
    coarse = []
    time = []
end
options = scheme.Observation.Analysis;
observations = emptyObservations();
if isempty(options.PointsPerDimension) || any(options.PointsPerDimension <= 0), return; end
names = fieldnames(options.Components);
for index = 1:numel(names)
    field = names{index}; ids = options.Components.(field);
    if isempty(ids), continue; end
    physical = [];
    hasDofs = isfield(state.Dofs, field) && ~isempty(state.Dofs.(field));
    if ~hasDofs
        if ~ismethod(scheme, 'samplePhysicalAssessment')
            error('mdemat:execution:assessState:MissingField', ...
                'The requested field %s is absent and has no physical sampling adapter.', field);
        end
        physical = scheme.samplePhysicalAssessment(state, coarse, field, time);
        if isempty(physical), continue; end
        availableIds = double(physical.ComponentIds(:).');
        if isempty(availableIds) || any(~isfinite(availableIds) | availableIds < 1 | availableIds ~= fix(availableIds)) || ...
                numel(unique(availableIds)) ~= numel(availableIds)
            error('mdemat:execution:assessState:Components', 'Physical component labels must be unique positive finite integers.');
        end
    else
        C = state.Dofs.(field);
        availableIds = 1:(state.XDisc.Element.ValueShape*size(C,2));
    end
    allComponents = ((ischar(ids) && isrow(ids)) || ...
        (isstring(ids) && isscalar(ids) && ~ismissing(ids))) && strcmpi(ids, 'all');
    reductions = struct('x', {{'L1','L2','max'}}, 'v', '');
    if isfield(options.Reductions, field), reductions = options.Reductions.(field); end
    if allComponents
        if ~strcmp(reductions.v, 'sequence')
            error('mdemat:execution:assessState:ComponentReduction', ...
                '''all'' requires an explicit sequence aggregation.');
        end
        ids = availableIds;
    end
    if ~isnumeric(ids) || ~isreal(ids) || ~isvector(ids)
        error('mdemat:execution:assessState:Components', ...
            'Select a real numeric component vector or the explicit sequence selector ''all''.');
    end
    ids = double(ids(:).');
    if any(ids < 1 | ids ~= fix(ids) | ~isfinite(ids)) || ~all(ismember(ids, availableIds)) || ...
            numel(unique(ids)) ~= numel(ids)
        error('mdemat:execution:assessState:Components', 'Invalid selected field component IDs.');
    end
    hasReference = isfield(options.Exacts, field) && ~isempty(options.Exacts.(field));
    if ~isempty(physical)
        [found, rows] = ismember(ids, physical.ComponentIds);
        if ~all(found)
            error('mdemat:execution:assessState:Components', 'The physical field omits selected IDs.');
        end
        U = physical.Values(rows,:); reference = physical.Reference(rows,:);
        plan = struct('Weights', physical.Weights);
        comparison = physical.Comparison; referenceId = physical.ReferenceId;
    elseif hasReference
        plan = mdemat.common.fem.samplingPlan(state.XDisc, options.PointsPerDimension);
        sampled=mdemat.common.fem.sampleField(state.XDisc,C,plan,valueLayout="componentsFirst");
        nv=state.XDisc.Element.ValueShape;
        sampled=reshape(permute(sampled,[1,3,2]),nv*size(C,2),[]);U=sampled(ids,:);
        reference = mdemat.common.fem.referenceValues( ...
            state.XDisc, options.Exacts.(field), plan, time,valueLayout="componentsFirst",callbackLayout=referenceLayout(state.XDisc));
        reference=reshape(permute(reference,[1,3,2]),state.XDisc.Element.ValueShape*size(reference,3),[]);
        if size(reference, 1) < max(ids)
            error('mdemat:execution:assessState:ReferenceComponents', ...
                'The reference for %s omits selected components.', field);
        end
        reference = reference(ids, :);
        comparison = 'exact'; referenceId = ['supplied:', field];
    else
        if isempty(coarse), continue; end
        if ~isfield(coarse.Dofs, field) || isempty(coarse.Dofs.(field))
            error('mdemat:execution:assessState:MissingCoarseField', ...
                'The coarse state omits field %s.', field);
        end
        scheme.assertComponentIdentity(state,coarse,field);
        if state.XDisc.Element.ValueShape~=coarse.XDisc.Element.ValueShape
            error('mdemat:execution:assessState:ComponentDimension','Fine and coarse intrinsic value components must agree.');
        end
        nv=state.XDisc.Element.ValueShape;
        samples=mdemat.common.fem.interlevelSamples(state.XDisc,C,coarse.XDisc, ...
            coarse.Dofs.(field),options.PointsPerDimension);
        plan=struct('Weights',samples.Weights);
        fineValues=samples.Fine;
        fineValues=reshape(permute(fineValues,[1,3,2]),nv*size(C,2),[]);
        reference=samples.Coarse;
        reference=reshape(permute(reference,[1,3,2]),nv*size(coarse.Dofs.(field),2),[]);
        if size(reference, 1) > size(fineValues, 1)
            error('mdemat:execution:assessState:ComponentDimension', ...
                'Fine component space cannot be smaller than the coarse space.');
        end
        reference(end+1:size(fineValues, 1), :) = 0;
        U = fineValues(ids, :); reference = reference(ids, :);
        comparison = 'interlevel'; referenceId = ['coarse:', field];
    end
    report = mdemat.utils.analyze.weightedError(U, reference, plan.Weights);
    spatialNorms = cellstr(string(reductions.x));
    for normIndex = 1:numel(spatialNorms)
        spatialNorm = spatialNorms{normIndex};
        switch spatialNorm
            case 'L1', errors = report.ComponentL1;
            case 'L2', errors = report.ComponentL2;
            case {'max','LInf'}, errors = report.ComponentLInf;
            otherwise
                error('mdemat:execution:assessState:SpatialNorm', ...
                    'Unknown spatial norm %s.', spatialNorm);
        end
        if isempty(reductions.v)
            for component = 1:numel(ids)
                observations(end+1) = observation(ids(component), errors(component), 'none'); %#ok<AGROW>
            end
        elseif strcmp(reductions.v, 'sequence')
            observations(end+1) = observation(ids, norm(errors, 2), 'sequence'); %#ok<AGROW>
        else
            error('mdemat:execution:assessState:ComponentNorm', ...
                'Unknown component aggregation %s.', reductions.v);
        end
    end
end
    function record = observation(componentIds, errorValue, componentNorm)
        resolvedIds = componentIds;
        if allComponents, componentIds = 'all'; end
        record = struct('Scale', state.XDisc.Mesh.computeMeasure(), 'Field', field, ...
            'ComponentIds', componentIds, 'SpatialNorm', spatialNorm, ...
            'ComponentNorm', componentNorm, 'Comparison', comparison, ...
            'Reference', referenceId, 'Error', errorValue, ...
            'ResolvedComponentIds', resolvedIds);
    end
end

function records = emptyObservations()
records = struct('Scale', {}, 'Field', {}, 'ComponentIds', {}, 'SpatialNorm', {}, ...
    'ComponentNorm', {}, 'Comparison', {}, 'Reference', {}, 'Error', {}, ...
    'ResolvedComponentIds', {});
end

function layout=referenceLayout(space)
if space.Element.ValueShape==1,layout="flat";else,layout="componentsFirst";end
end
