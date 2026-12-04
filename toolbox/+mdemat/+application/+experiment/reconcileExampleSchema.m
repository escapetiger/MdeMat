function item=reconcileExampleSchema(item,source)
%RECONCILEEXAMPLESCHEMA Combine scientific help with the saved options contract.
% Defaults remain data. The GUI submits only deliberately edited overrides.
item.Source=source;item.SourceDefaults=struct();item.SourceStamp="";
item.DefaultParameters=struct();
item.SchemaDiagnostics=source.Diagnostics;
item.SampleAvailable=true;item.SampleDiagnostics=strings(0,1);
original=item.Parameters;template=original(1);item.Parameters=repmat(template,1,0);
if ~source.Valid
    item.Runnable=false;item.UnavailableReason=join(source.Diagnostics,newline);return;
end
for declaration=source.Parameters
    position=find(string({original.Name})==declaration.Name,1);
    if isempty(position)
        % Synthesized names are not owner-authored label overrides. Leave
        % help empty so the common mathematical vocabulary can supply it.
        parameter=template;parameter.Name=declaration.Name;parameter.Label="";
        parameter.Description="";parameter.Help="";
    else
        parameter=original(position);
    end
    parameter.Kind=declaration.Type;parameter.NativeType=declaration.Type;parameter.Shape=declaration.Shape;
    parameter.Required=declaration.Required;parameter.AllowEmpty=declaration.AllowEmpty;
    parameter.Integer=declaration.Integer;parameter.Minimum=declaration.Minimum;
    parameter.Maximum=declaration.Maximum;parameter.ExclusiveMinimum=declaration.ExclusiveMinimum;
    parameter.ExclusiveMaximum=declaration.ExclusiveMaximum;parameter.Choices=declaration.Choices;
    if declaration.Type==""&&declaration.HasDefault
        if declaration.Name=="runtime"&&isstruct(declaration.Default),parameter.Kind="struct";
        elseif ismember(item.Id,["beamRadiationExample","gaussianRadiationExample"])&& ...
                ismember(declaration.Name,["absorption","source"])&& ...
                (isempty(declaration.Default)||isnumeric(declaration.Default)&& ...
                isscalar(declaration.Default)&&isreal(declaration.Default)&&isfinite(declaration.Default))
            % These native arguments also accept MATLAB function handles.
            % The data-only editor exposes their scalar-or-model alternative.
            parameter.Kind="double";parameter.Shape="scalar";parameter.AllowEmpty=true;
        elseif declaration.Name=="integrator"&&(isempty(declaration.Default)|| ...
                ischar(declaration.Default)&&isrow(declaration.Default)|| ...
                isstring(declaration.Default)&&isscalar(declaration.Default))
            parameter.Kind="string";parameter.Shape="scalar";parameter.AllowEmpty=true;
            if ~isempty(position),parameter.Choices=original(position).Choices;end
        elseif isempty(declaration.Default)
            parameter.Kind="empty";
        end
    end
    if ~ismember(parameter.Kind,["double","logical","string","struct","cell","empty"])
        item.SchemaDiagnostics(end+1,1)="The GUI requires an explicitly declared plain-data type for option "+declaration.Name+".";
    end
    if declaration.Positional&&item.Id~="mergePlasmaResults"
        item.SchemaDiagnostics(end+1,1)="New positional argument requires explicit invocation support: "+declaration.Name;
    end
    fixedNames=["meshType","meshSeed","plot","outputDirectory","overwrite","configFile"];
    fixedKinds=["string","double","logical","string","logical","string"];
    fixed=find(fixedNames==declaration.Name,1);
    if ~isempty(fixed)&&(declaration.Type~=fixedKinds(fixed)||declaration.Shape=="pair")
        item.SchemaDiagnostics(end+1,1)="Fixed GUI control has an incompatible type or shape: "+declaration.Name+".";
    end
    if declaration.Name=="meshSeed"
        parameter.Shape="scalar";parameter.Integer=true;parameter.AllowEmpty=false;
        parameter.Minimum=0;parameter.Maximum=double(intmax('uint32'));
        parameter.ExclusiveMinimum=false;parameter.ExclusiveMaximum=false;
    elseif declaration.Name=="runtime"
        parameter.Shape="scalar";parameter.AllowEmpty=false;
    end
    if declaration.HasDefault
        parameter.Default=declaration.Default;parameter.DefaultText=declaration.DefaultText;
        item.SourceDefaults.(declaration.Name)=declaration.Default;
        try
            % Field assignment keeps a cell-valued option inside one record;
            % struct(name,cellValue) would expand it into a struct array.
            supplied=struct();supplied.(declaration.Name)=declaration.Default;
            mdemat.application.experiment.validateOptions(supplied,source.Parameters);
            if declaration.Name=="meshSeed"
                assert(isnumeric(declaration.Default)&&isscalar(declaration.Default)&&isfinite(declaration.Default)&& ...
                    declaration.Default>=0&&declaration.Default<=double(intmax('uint32'))&&declaration.Default==fix(declaration.Default), ...
                    'mdemat:experiment:InvalidParameter','meshSeed requires one uint32-range integer.');
            end
        catch failure
            item.SchemaDiagnostics(end+1,1)="Invalid source default for "+declaration.Name+": "+string(failure.message);
        end
    else
        parameter.Default=[];parameter.DefaultText="(omitted unless supplied)";
        if declaration.Required,parameter.DefaultText="(required)";end
    end
    % Common help is defined once. Only different owner-specific meanings
    % need text in the catalog resource; empty metadata inherits this help.
    context=struct('Id',item.Id,'Family',item.Family,'Parameters',parameter);
    help=mdemat.application.experiment.parameterInfo(context,declaration.Name);
    parameter.Label=help.Label;parameter.Description=help.Description;
    parameter.Help=help.Description;
    item.Parameters(end+1)=parameter;
end
% Initial editing inherits the actual source/file values without hidden overrides.
declared=reshape(string({source.Parameters.Name}),1,[]);
removed=setdiff(string(fieldnames(item.SampleParameters)),declared);
if ~isempty(removed)
    item.SampleAvailable=false;
    item.SampleDiagnostics="Sample contains options removed from the source: "+join(removed,", ");
end
if item.SampleAvailable
    try
        item.SampleParameters=mdemat.application.experiment.validateOptions(item.SampleParameters,source.Parameters);
    catch failure
        item.SampleAvailable=false;item.SampleDiagnostics="Sample options need correction: "+string(failure.message);
    end
end
item.Runnable=item.Available&&isempty(item.SchemaDiagnostics);
if ~item.Runnable,item.UnavailableReason=join(item.SchemaDiagnostics,newline);end
end
