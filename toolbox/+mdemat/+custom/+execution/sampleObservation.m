function datasets = sampleObservation(scheme, state, time, includeNumeric)
%SAMPLEOBSERVATION Sample an explicitly requested plotting frame in execution.
%   Geometry/FEM/physical reference interpretation belongs here and in the
%   model's samplePlotFields/samplePlotReferences methods, never in tools.
arguments
    scheme mdemat.custom.execution.Scheme
    state mdemat.custom.execution.SpatialState
    time = []
    includeNumeric (1, 1) logical = true
end
options = scheme.Observation.Plot;
datasets = struct();
if isempty(options.PointsPerDimension) || any(options.PointsPerDimension <= 0)
    return;
end
[plan,mesh] = scheme.plotSampling(state.XDisc,options.PointsPerDimension,options.ShowMesh);
types = options.DatasetTypes;
if isempty(fieldnames(types)), types.NUMERIC = 'numeric'; end
names = fieldnames(types);
numeric = []; exact = [];
for index = 1:numel(names)
    name = names{index};
    type = char(types.(name));
    switch type
        case 'numeric'
            if ~includeNumeric, continue; end
            if isempty(numeric), numeric = scheme.samplePlotFields(state, plan); end
            fields = numeric;
        case 'exact'
            if isempty(exact), exact = scheme.samplePlotReferences(state, plan, time); end
            fields = exact;
        case 'fixed'
            if isfield(options.FixedData, name)
                fixed=options.FixedData.(name);
                % Untagged data are intentionally static. A time-tagged
                % numerical reference must never stand in for another time.
                if ~isfield(fixed,'Time')||matchingReferenceTime(fixed.Time,time)
                    datasets.(name)=struct('Type',fixed.Type,'Data',fixed.Data);
                end
            end
            continue;
        otherwise
            error('mdemat:execution:sampleObservation:DatasetType', ...
                'Dataset %s has an unsupported source type.', name);
    end
    if ~isempty(mesh)
        namesOfFields=fieldnames(fields);
        for f=1:numel(namesOfFields)
            view=fields.(namesOfFields{f});
            if isfield(view,'Axes'),dimension=numel(view.Axes);else,dimension=size(view.Coordinates,1);end
            % Kinetic phase-space pictures need their own physical geometry;
            % a spatial 1-D mesh must not be presented as a 2-D phase mesh.
            if dimension==size(mesh.Coordinates,1),view.Mesh=mesh;end
            fields.(namesOfFields{f})=view;
        end
    end
    datasets.(name) = struct('Type', type, 'Data', fields);
end
end
