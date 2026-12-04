function output = plasmaStudyResult(experiment, options, state, data, execution)
%PLASMASTUDYRESULT Preserve research payloads in the common example contract.
% Tables contain every returned scientific table. Details retains diagnostics
% and other original study data without adding experiment-specific top fields.
if nargin<5,execution=struct();end
tables = struct();
if istable(data)
    tables.Result = data;
elseif iscell(data)
    for index = 1:numel(data)
        if istable(data{index})
            tables.(sprintf('Study%d',index)) = data{index};
        elseif isstruct(data{index})
            tables = appendTables(tables,data{index},sprintf('Study%d_',index));
        end
    end
elseif isstruct(data)
    tables = appendTables(tables,data,'');
end
report = struct(); solution = [];
if ~isempty(state)
    solution = state.Dofs;
    report = struct('completed',true,'diagnostics',state.History);
end
if isstruct(data) && isscalar(data) && isempty(fieldnames(tables))
    report = data;
    if isfield(report,'state'),report = rmfield(report,'state');end
end
if ~isempty(fieldnames(execution))
    report.Execution = execution;
end
% Apply the same mesh identity to tables returned in memory and exported.
for name = fieldnames(tables).'
    metadata = tables.(name{1}).Properties.UserData;
    if ~isstruct(metadata) || ~isscalar(metadata),metadata=struct('StudyMetadata',{metadata});end
    metadata.MeshType=options.meshType;metadata.MeshSeed=options.meshSeed;
    tables.(name{1}).Properties.UserData=metadata;
end
manifest = struct();
if options.write
    directory = mdemat.utils.environment.outputDirectory(char(experiment),options.outputDirectory);
    metadata = struct('Problem','plasma','Experiment',experiment, ...
        'MeshType',options.meshType,'MeshSeed',options.meshSeed);
    if ~isempty(fieldnames(tables))
        manifest = mdemat.custom.execution.writeStudyTables(directory,tables, ...
            prefix=experiment,report=report,metadata=metadata,overwrite=options.overwrite);
    else
        file = fullfile(directory,char(experiment+"_report.json"));
        reused = isfield(report,'Reuse') && isfile(file);
        if ~reused
            mdemat.utils.io.writeRecord(file,struct('Metadata',metadata,'Report',report), ...
                createDirectory=true,overwrite=options.overwrite);
        end
        manifest = struct('ReportFile',string(file));
    end
end
visualization = [];
if options.plot
    visualization = setdiff(findall(groot,'Type','figure'),options.beforeFigures);
end
output = mdemat.common.execution.exampleResult("plasma",experiment,options.meshType, ...
    state=state,solution=solution,tables=tables,report=report,manifest=manifest, ...
    visualization=visualization, ...
    details=struct('StudyData',{data},'MeshSeed',options.meshSeed,'Options',options.optionInfo));
end

function tables = appendTables(tables,data,prefix)
if ~isscalar(data),return;end
names = fieldnames(data);
for index = 1:numel(names)
    name = names{index};value = data.(name);
    if istable(value)
        tables.([prefix,name]) = value;
    elseif isstruct(value) && isscalar(value)
        tables = appendTables(tables,value,[prefix,name,'_']);
    end
end
end
