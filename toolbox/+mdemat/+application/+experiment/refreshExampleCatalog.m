function [catalog,changes]=refreshExampleCatalog(previous,options)
%REFRESHEXAMPLECATALOG Compare saved source with a previous plain source state.
%   [catalog,state]=refreshExampleCatalog(); later pass STATE, not just Stamp:
%   [catalog,next]=refreshExampleCatalog(state,force=true). No algorithm is
%   run/reloaded, and no classes or caller variables are cleared. A running
%   experiment must defer reconfiguration until its accepted boundary ends.
arguments
    previous = []
    options.force (1,1) logical = false
end
root=mdemat.utils.environment.toolboxRoot();oldSnapshot=[];oldEntries=struct([]);
if ~isempty(previous)
    assert(isstruct(previous)&&isscalar(previous)&&isfield(previous,'Snapshot'), ...
        'mdemat:experiment:SourceState','Pass the previous refresh state, not a bare stamp.');
    oldSnapshot=previous.Snapshot.Production;oldEntries=previous.Snapshot.Entries;
end
[production,source]=mdemat.application.experiment.sourceFingerprint(root,oldSnapshot,force=options.force);
catalog=mdemat.application.experiment.exampleCatalog(force=options.force);
metadata=readBytes(fullfile(root,'resources','experiments.json'));metadataSHA=digest(metadata);
entries=repmat(struct('Id',"",'SourceSHA256',"",'SchemaSHA256',"",'DefaultSHA256',"",'Parameters',struct([])),numel(catalog),1);
schemaChanges=repmat(struct('Id',"",'Added',strings(0,1),'Removed',strings(0,1), ...
    'Changed',strings(0,1),'Diagnostics',strings(0,1)),0,1);
changedIds=strings(0,1);diagnostics=source.Diagnostics;
for index=1:numel(catalog)
    item=catalog(index);entry=struct('Id',item.Id,'SourceSHA256',item.Source.SHA256, ...
        'SchemaSHA256',item.Source.SchemaSHA256,'DefaultSHA256',item.Source.DefaultSHA256,'Parameters',item.Source.Parameters);entries(index)=entry;
    for message=reshape(item.SchemaDiagnostics,1,[]),diagnostics(end+1,1)=item.Id+": "+message;end
    if isempty(previous),continue;end
    match=find(string({oldEntries.Id})==item.Id,1);
    change=struct('Id',item.Id,'Added',strings(0,1),'Removed',strings(0,1), ...
        'Changed',strings(0,1),'Diagnostics',item.SchemaDiagnostics);
    if isempty(match)
        change.Added=reshape(string({entry.Parameters.Name}),[],1);changedIds(end+1,1)=item.Id;
    else
        before=oldEntries(match);oldNames=string({before.Parameters.Name});names=string({entry.Parameters.Name});
        change.Added=reshape(setdiff(names,oldNames,'stable'),[],1);
        change.Removed=reshape(setdiff(oldNames,names,'stable'),[],1);
        for name=reshape(intersect(names,oldNames,'stable'),1,[])
            a=before.Parameters(oldNames==name);b=entry.Parameters(names==name);
            if ~isequaln(a,b),change.Changed(end+1,1)=name;end
        end
        if before.SourceSHA256~=entry.SourceSHA256||before.SchemaSHA256~=entry.SchemaSHA256|| ...
                ~isfield(before,'DefaultSHA256')||before.DefaultSHA256~=entry.DefaultSHA256
            changedIds(end+1,1)=item.Id;
        end
    end
    if ~isempty(change.Added)||~isempty(change.Removed)||~isempty(change.Changed)||~isempty(change.Diagnostics)
        schemaChanges(end+1,1)=change;
    end
end
stamp=digest(unicode2native(char(production.Stamp+"|"+metadataSHA),'UTF-8'));
catalogueSourceStamp(stamp);
for index=1:numel(catalog),catalog(index).SourceStamp=stamp;end
changed=~isempty(previous)&&string(previous.Stamp)~=stamp;
if ~isempty(previous)&&previous.Snapshot.MetadataSHA256~=metadataSHA
    source.SourceChanges(end+1,1)="resources/experiments.json";
end
entryPaths=replace(string({catalog.RelativePath}),'\','/');
for item=reshape(catalog,1,[])
    if strlength(item.Source.DefaultFile)>0
        entryPaths(end+1)=replace(extractAfter(item.Source.DefaultFile,strlength(root)+1),'\','/');
    end
end
sharedChanged=~isempty(setdiff(source.SourceChanges,entryPaths));
if changed&&(sharedChanged||isempty(changedIds)||previous.Snapshot.MetadataSHA256~=metadataSHA)
    % A shared algorithm/helper or descriptions may affect any public case.
    changedIds=reshape([catalog.Id],[],1);
end
changes=struct('Stamp',stamp,'Changed',changed,'ChangedIds',unique(changedIds,'stable'), ...
    'SchemaChanges',schemaChanges,'ClassChanges',source.ClassChanges, ...
    'SourceChanges',source.SourceChanges,'RequiresNewSession',source.RequiresNewSession, ...
    'LoadedDefinitionChanges',source.LoadedDefinitionChanges,'Diagnostics',diagnostics, ...
    'BaselineLoadedDefinitions',source.BaselineLoadedDefinitions,'LoadedIdentityScope',source.LoadedIdentityScope, ...
    'BaselineEstablished',isempty(previous), ...
    'Snapshot',struct('Production',production,'Entries',entries,'MetadataSHA256',metadataSHA));
end

function value=readBytes(file)
stream=fopen(file,'rb');assert(stream>=0,'mdemat:experiment:SourceRead','Cannot read source %s.',file);
guard=onCleanup(@()fclose(stream)); %#ok<NASGU>
value=fread(stream,Inf,'*uint8');
end

function value=digest(bytes)
algorithm=java.security.MessageDigest.getInstance('SHA-256');algorithm.update(uint8(bytes));
value=string(reshape(lower(dec2hex(typecast(algorithm.digest(),'uint8'),2)).',1,[]));
end
