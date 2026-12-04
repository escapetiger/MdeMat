function layouts = configurePlotLayouts(scheme, datasets)
%CONFIGUREPLOTLAYOUTS Bind stable field/component/dataset identities to figures.
%   Sampling and layout selection belong to execution. The graphics session
%   receives only value specifications and does not infer physical fields.
layouts = struct('Name', {}, 'Size', {}, 'Panels', {});
options = scheme.Observation.Plot;
if isempty(options.Modes), return; end
ids = string(fieldnames(options.DatasetTypes)).';
if isempty(ids), ids = string(fieldnames(datasets)).'; end
fields = fieldnames(options.Components);
modes = string(options.Modes);
for modeIndex = 1:numel(modes)
    mode = char(modes(modeIndex));
    for field = 1:numel(fields)
        name = fields{field};
        components = options.Components.(name);
        for component = components(:).'
            available=ids(arrayfun(@(id)hasComponent(datasets,id,name,component),ids));
            if isempty(available),continue;end
            % Curves can compare datasets on one scientific graph. Spatial
            % colour fields need one figure per dataset, not nested subplots.
            % Unlike an explicit user layout, automatic figures need no empty
            % reference placeholders when that field/component is absent.
            if any(ismember(mode,{'2d','3d','points'}))
                groups=num2cell(available);
            else
                groups={available};
            end
            for group=1:numel(groups)
                panelMode=geometryMode(mode,datasets,name,groups{group});
                panel=struct('Mode',panelMode,'Field',name, ...
                    'ComponentId',component,'DatasetIds',groups{group});
                layouts(end+1)=struct('Name',sprintf('profile%d',numel(layouts)+1), ...
                    'Size',[1,1],'Panels',panel); %#ok<AGROW>
            end
        end
    end
end
end

function tf=hasComponent(datasets,id,field,component)
tf=isfield(datasets,id)&&isfield(datasets.(id).Data,field);
if tf,tf=any(datasets.(id).Data.(field).ComponentIds==component);end
end

function mode=geometryMode(mode,datasets,field,names)
for k=1:numel(names)
    data=datasets.(names(k)).Data;
    if ~isfield(data,field),continue;end
    view=data.(field);
    if isfield(view,'Coordinates')&&size(view.Coordinates,1)==3
        if strcmp(mode,'3d'),mode='points';
        elseif strcmp(mode,'slice1d')
            error('mdemat:execution:PlotCapability','Unstructured three-dimensional samples support points; a tensor slice requires explicit tensor axes.');
        end
    end
end
end
