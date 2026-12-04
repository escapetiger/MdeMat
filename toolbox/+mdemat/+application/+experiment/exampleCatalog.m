function catalog=exampleCatalog(options)
%EXAMPLECATALOG Declared public example interfaces for the experiment window.
%   C=mdemat.application.experiment.exampleCatalog() returns the complete
%   toolbox-managed catalog. Mathematical descriptions come from the static
%   resource; saved argument declarations supply actual data defaults.
%   Source parsing never evaluates expressions or executes the entrypoint.
%   Only problem-oriented application examples appear here. Mathematical
%   method fixtures and third-party reference drivers are not GUI entries.
arguments
    options.force (1,1) logical = false
    options.id (1,1) string = ""
end
root=string(mdemat.utils.environment.toolboxRoot());
resource=fullfile(root,'resources','experiments.json');
metadata=fileread(resource);
persistent cachedRoot cachedMetadata bases entries
if isempty(cachedRoot)||cachedRoot~=root||~strcmp(cachedMetadata,metadata)
    bases=normalizeCatalog(jsondecode(metadata),root);
    cachedRoot=root;cachedMetadata=metadata;entries=cell(size(bases));
end
stamp=catalogueSourceStamp();indices=1:numel(bases);
if strlength(options.id)>0
    indices=find(string({bases.Id})==options.id);
    if numel(indices)~=1
        error('mdemat:experiment:UnknownExample','Unknown example identifier: %s.',options.id);
    end
end
for position=1:numel(indices)
    index=indices(position);item=bases(index);
    source=mdemat.application.experiment.inspectExampleSource(item.AbsolutePath,force=options.force);
    cached=entries{index};
    if ~isempty(cached)&&cached.Source.SHA256==source.SHA256&& ...
            cached.Source.SchemaSHA256==source.SchemaSHA256&& ...
            cached.Source.DefaultSHA256==source.DefaultSHA256
        item=cached;
    else
        item=mdemat.application.experiment.reconcileExampleSchema(item,source);
        validateStudyNavigation(item);
        item.DefaultJSON=string(jsonencode(item.DefaultParameters,PrettyPrint=true));
        item.ParameterDescription=parameterDescription(item);
    end
    % The production stamp changes independently of this entry's schema.
    item.Available=isfile(item.AbsolutePath);item.SourceStamp=stamp;
    entries{index}=item;
    if position==1,catalog=repmat(item,1,numel(indices));end
    catalog(position)=item;
end
end

function catalog=normalizeCatalog(record,root)
catalog=reshape(record.Entries,1,[]);
for index=1:numel(catalog)
    item=catalog(index);
    for field={'Id','Name','Title','Family','FamilyTitle','RelativePath','Role', ...
            'Description','ScientificDescription','Equation','Purpose','Scope', ...
            'Usage','SampleDescription','SolverChoices','VisualizationDescription','CanonicalId','EquationId','EquationTitle'}
        item.(field{1})=string(item.(field{1}));
    end
    if ~isfield(item,'WorkflowTitle'),item.WorkflowTitle=item.Title;
    else,item.WorkflowTitle=string(item.WorkflowTitle);end
    item.Dimensions=reshape(double(item.Dimensions),1,[]);
    assert(~isempty(item.Dimensions)&&all(ismember(item.Dimensions,0:3))&& ...
        numel(unique(item.Dimensions))==numel(item.Dimensions), ...
        'mdemat:experiment:CatalogOrganization','Dimensions must declare distinct supported spatial dimensions.');
    item.StudyKinds=reshape(string(item.StudyKinds),1,[]);
    assert(~isempty(item.StudyKinds)&&all(ismember(item.StudyKinds, ...
        ["simulation","space","time","joint","accuracy","boundary","benchmark","reference","regime","utility"])), ...
        'mdemat:experiment:CatalogOrganization','StudyKinds must describe actual experiment contracts.');
    assert(isstruct(item.StudyPatches)&&isscalar(item.StudyPatches)&& ...
        isequal(sort(string(fieldnames(item.StudyPatches))),sort(item.StudyKinds.')), ...
        'mdemat:experiment:CatalogOrganization','Every study kind must have exactly one native data patch.');
    item.MeshTypes=reshape(string(item.MeshTypes),1,[]);
    assert(islogical(item.BrowserVisible)&&isscalar(item.BrowserVisible), ...
        'mdemat:experiment:CatalogOrganization','BrowserVisible must be one logical value.');
    item.Parameters=reshape(item.Parameters,1,[]);
    [item.Parameters.Help]=deal("");
    [item.Parameters.NativeType]=deal("");
    for k=1:numel(item.Parameters)
        parameter=item.Parameters(k);
        for field={'Name','Label','Kind','DefaultText','Description','Shape'}
            parameter.(field{1})=string(parameter.(field{1}));
        end
        if parameter.Kind=="string",parameter.Choices=reshape(string(parameter.Choices),1,[]);
        elseif isnumeric(parameter.Choices),parameter.Choices=reshape(double(parameter.Choices),1,[]);end
        parameter.Help=parameter.Description;
        item.Parameters(k)=parameter;
    end
    item.AbsolutePath=string(fullfile(root,item.RelativePath));
    item.Available=isfile(item.AbsolutePath);
    item.Runnable=true;
    item.UnavailableReason="";
    if ~item.Available
        item.UnavailableReason="Example source file is missing: "+item.RelativePath;
    end
    item.Version=string(record.Version);
    if index==1,expanded=repmat(item,size(catalog));end
    expanded(index)=item;
end
catalog=expanded;
ids=[catalog.Id];
for item=catalog
    canonical=find(ids==item.CanonicalId,1);
    assert(item.EquationId==item.CanonicalId,'mdemat:experiment:CatalogOrganization', ...
        'The equation identity must select the actual canonical entry.');
    auxiliary=ismember(item.Role,["configuration","postprocess"])&& ...
        ~item.BrowserVisible&&item.CanonicalId==item.Id;
    assert(~isempty(canonical)&&catalog(canonical).Family==item.Family&& ...
        (auxiliary||catalog(canonical).BrowserVisible), ...
        'mdemat:experiment:CatalogOrganization', ...
        'CanonicalId selects a visible problem in the same family; only explicit hidden configuration/postprocess tools may select themselves.');
end
end

function description=parameterDescription(item)
lines=item.Title+newline+item.ScientificDescription+newline+ ...
    "Mathematical model: "+item.Equation+newline+"Study purpose: "+item.Purpose+newline+ ...
    "Scope: "+item.Scope+newline+"Methods: "+item.SolverChoices+newline+newline+ ...
    "Visualization: "+item.VisualizationDescription+newline+ ...
    "Review ordinary source/file defaults or adopt a declared study with Load study example. Editing creates an override; Reset restores inheritance.";
for parameter=item.Parameters
    lines(end+1,1)=parameter.Label+" ("+parameter.Name+"): "+parameter.Description+" Source default: "+parameter.DefaultText;
end
lines(end+1,1)="All model, algorithm and study values use the same named options. Defaults < personalized configFile < explicit options.";
lines(end+1,1)="Inputs are value data; MATLAB expressions and callbacks are not evaluated. Omission preserves the entry default.";
lines(end+1,1)="Declared infinite collision parameters tau0/tau0Levels accept the exact JSON data string ""Inf"".";
lines(end+1,1)="Normal-study example: "+newline+item.Usage;
description=join(lines,newline);
end


function validateStudyNavigation(item)
% Validate navigation data without evaluating or invoking a public example.
if ~item.Source.Valid,return;end
position=find(string({item.Source.Parameters.Name})=="dimension",1);
if ~isempty(position)
    choices=item.Source.Parameters(position).Choices;
    assert(isnumeric(choices)&&all(ismember(item.Dimensions,choices)), ...
        'mdemat:experiment:CatalogOrganization','Declared dimensions must be supported by the native dimension option.');
else
    assert(isscalar(item.Dimensions),'mdemat:experiment:CatalogOrganization', ...
        'An entry without a native dimension option must declare one fixed spatial dimension.');
end
for kind=item.StudyKinds
    patch=item.StudyPatches.(kind);
    assert(isstruct(patch)&&isscalar(patch)&&mdemat.utils.base.isPlainValue(patch), ...
        'mdemat:experiment:CatalogOrganization','Navigation edits require one plain native option record.');
    mdemat.application.experiment.validateOptions(patch,item.Source.Parameters);
end
end
