function [snapshot,changes]=sourceFingerprint(root,previous,options)
%SOURCEFINGERPRINT Inspect saved production files without loading their code.
%   The two production roots are +mdemat (all six layers) and examples.
%   Unchanged code/native mtime/size records reuse their digest; small options
%   files are always content-checked. force=true verifies every source byte.
arguments
    root (1,1) string
    previous = []
    options.force (1,1) logical = false
end
empty=struct('Path',"",'Bytes',0,'DateNum',0,'SHA256',"",'IsClass',false,'ClassDirectory',"",'Native',false);
old=repmat(empty,0,1);
if isstruct(previous)&&isscalar(previous)&&isfield(previous,'Files'),old=previous.Files;end
oldPaths=reshape(string({old.Path}),[],1);diagnostics=strings(0,1);
[~,~,cached,cachedStamp]=sessionDefinitions(root);cachedPaths=reshape(string({cached.Path}),[],1);
listing=dir(root);listing=listing([]);
for folder=["+mdemat","examples","resources/basis"]
    directory=fullfile(root,folder);if ~isfolder(directory),continue;end
    entries=dir(fullfile(directory,'**','*'));entries=entries(~[entries.isdir]);
    names=reshape(string({entries.name}),[],1);
    native=endsWith(names,".p")|~cellfun('isempty',regexp(cellstr(names),'\.mex[^.]*$','once'));
    basisData=(folder=="resources/basis")&endsWith(names,".mat");
    keep=endsWith(names,[".m",".c",".cpp"])|native|names=="config.txt"|endsWith(names,".options.json")|basisData;
    if isempty(listing),listing=entries(keep);else,listing=[listing;entries(keep)];end %#ok<AGROW>
end
fullPaths=reshape(string({listing.folder}),[],1)+filesep+reshape(string({listing.name}),[],1);
paths=replace(extractAfter(fullPaths,strlength(root)+1),'\','/');
[paths,order]=sort(paths);listing=listing(order);fullPaths=fullPaths(order);
bytes=reshape([listing.bytes],[],1);dates=reshape([listing.datenum],[],1);
[known,matches]=ismember(paths,cachedPaths);
unchanged=~options.force&&strlength(cachedStamp)>0&&numel(paths)==numel(cached)&&all(known);
if unchanged
    unchanged=all(bytes==reshape([cached(matches).Bytes],[],1))&& ...
        all(dates==reshape([cached(matches).DateNum],[],1));
end
if unchanged
    % Data defaults are small and may be atomically replaced while preserving
    % mtime/size. Their bytes, unlike code analysis, are checked each probe.
    for index=reshape(find(endsWith(paths,".options.json")),1,[])
        if bytes(index)>1024^2||digest(readBytes(fullPaths(index)))~=cached(matches(index)).SHA256
            unchanged=false;break;
        end
    end
end
if unchanged
    % Only our own actual observation can supply reusable identities; caller
    % snapshots may be synthetic. Directory/stat checks still detect edits.
    files=cached;stamp=cachedStamp;
else
    files=repmat(empty,numel(paths),1);
    for index=1:numel(paths)
        record=empty;if known(index),record=cached(matches(index));end
        record.Path=paths(index);record.Bytes=bytes(index);record.DateNum=dates(index);
        [~,~,extension]=fileparts(fullPaths(index));record.Native=startsWith(extension,".mex")||extension==".p";
        if ~known(index)
            owner=regexp(char(paths(index)),'^(.*?/@[^/]+)(?:/|$)','tokens','once');
            if extension==".m"&&~isempty(owner)
                record.ClassDirectory=string(owner{1});record.IsClass=true;
            end
        end
        sameStat=known(index)&&cached(matches(index)).Bytes==bytes(index)&&cached(matches(index)).DateNum==dates(index);
        if options.force||~sameStat||endsWith(record.Path,".options.json")
            try
                assert(~endsWith(record.Path,".options.json")||record.Bytes<=1024^2, ...
                    'mdemat:experiment:DefaultOptions','Default options exceed 1 MiB.');
                content=readBytes(fullPaths(index));record.SHA256=digest(content);
                sameContent=known(index)&&cached(matches(index)).SHA256==record.SHA256;
                if extension==".m"&&~sameContent
                    record.IsClass=strlength(record.ClassDirectory)>0||classSource(native2unicode(reshape(content,1,[]),'UTF-8'));
                end
            catch failure
                record.SHA256="";
                diagnostics(end+1,1)="Cannot read production source: "+paths(index)+" "+string(failure.identifier);
            end
        end
        files(index)=record;
    end
    identity=paths+"|"+reshape(string({files.SHA256}),[],1);
    if isempty(identity),identityText="";else,identityText=join(identity,newline);end
    stamp=digest(unicode2native(char(identityText),'UTF-8'));
end
changed=strings(0,1);classes=strings(0,1);nativeChanged=strings(0,1);baseline=isempty(previous);
if ~baseline
    [existed,oldMatches]=ismember(paths,oldPaths);different=~existed;
    different(existed)=reshape(string({old(oldMatches(existed)).SHA256}),[],1)~= ...
        reshape(string({files(existed).SHA256}),[],1);
    changed=paths(different);
    classFlags=reshape([files.IsClass],[],1);nativeFlags=reshape([files.Native],[],1);
    classFlags(existed)=classFlags(existed)|reshape([old(oldMatches(existed)).IsClass],[],1);
    classes=paths(different&classFlags);nativeChanged=paths(different&nativeFlags);
    removed=~ismember(oldPaths,paths);removedFiles=old(removed);
    changed=[changed;oldPaths(removed)];
    classes=[classes;reshape(string({removedFiles([removedFiles.IsClass]).Path}),[],1)];
    nativeChanged=[nativeChanged;reshape(string({removedFiles([removedFiles.Native]).Path}),[],1)];
end
loaded=normalizePaths(string(inmem('-completenames')));
loadedChanges=strings(0,1);
for path=reshape(unique([classes;nativeChanged],'stable'),1,[])
    if loadedDefinition(root,path,loaded),loadedChanges(end+1,1)=path;end
end
[sessionChanges,baselineLoaded]=sessionDefinitions(root,files,loaded,stamp);
loadedChanges=unique([loadedChanges;sessionChanges],'stable');
for path=reshape(changed,1,[])
    [~,~,extension]=fileparts(path);
    if ismember(extension,[".c",".cpp"])
        diagnostics(end+1,1)="Native source changed and requires an explicit rebuild. Refresh does not compile or clear MEX files: "+path;
    end
end
sameRoot=~isstruct(previous)||~isfield(previous,'Root')||normalizePaths(previous.Root)==normalizePaths(root);
if ~sameRoot
    diagnostics(end+1,1)="The production source root changed. A new MATLAB session must verify the loaded definitions.";
end
snapshot=struct('Root',root,'Files',files,'Stamp',stamp);
changes=struct('SourceChanges',unique(changed,'stable'),'ClassChanges',unique(classes,'stable'), ...
    'LoadedDefinitionChanges',loadedChanges,'RequiresNewSession',~isempty(loadedChanges)||~sameRoot, ...
    'Diagnostics',diagnostics,'BaselineEstablished',baseline, ...
    'BaselineLoadedDefinitions',baselineLoaded,'LoadedIdentityScope', ...
    'Saved-source changes since this MATLAB session first observed the production root. The earlier in-memory byte identity of definitions already loaded at that baseline cannot be reconstructed.');
end

function [sticky,baselineLoaded,cached,cachedStamp]=sessionDefinitions(root,files,loaded,stamp)
% Only actual inspections update this session record. Caller-supplied previous
% snapshots may be synthetic and must never contaminate persistent safety.
persistent roots observed changes initialLoaded identities
if isempty(roots),roots=strings(0,1);observed=cell(0,1);changes=cell(0,1);initialLoaded=cell(0,1);identities=strings(0,1);end
key=normalizePaths(root);index=find(roots==key,1);
if nargin==1
    sticky=strings(0,1);baselineLoaded=strings(0,1);cachedStamp="";
    if isempty(index),cached=struct('Path',{},'Bytes',{},'DateNum',{},'SHA256',{},'IsClass',{},'ClassDirectory',{},'Native',{});
    else,cached=observed{index};cachedStamp=identities(index);end
    return;
end
if isempty(index)
    roots(end+1,1)=key;index=numel(roots);observed{index,1}=files;changes{index,1}=strings(0,1);
    prefix=key+"/";relative=extractAfter(loaded(startsWith(loaded,prefix)),strlength(prefix));
    eligible=string({files([files.IsClass]|[files.Native]).Path});
    initialLoaded{index,1}=reshape(eligible(ismember(normalizePaths(eligible),relative)),[],1);
elseif identities(index)~=stamp
    before=observed{index};beforePaths=string({before.Path});paths=string({files.Path});
    candidates=strings(0,1);
    for position=1:numel(files)
        old=find(beforePaths==files(position).Path,1);
        if ~isempty(old)&&before(old).SHA256~=files(position).SHA256&& ...
                (files(position).IsClass||files(position).Native||before(old).IsClass||before(old).Native)
            candidates(end+1,1)=files(position).Path;
        end
    end
    removed=setdiff(beforePaths,paths,'stable');
    for path=reshape(removed,1,[])
        record=before(beforePaths==path);
        if record.IsClass||record.Native,candidates(end+1,1)=path;end
    end
    for path=reshape(candidates,1,[])
        if loadedDefinition(root,path,loaded),changes{index}(end+1,1)=path;end
    end
    % Unloaded changes can safely become the next observed baseline; loading
    % the unchanged new class later is not itself a source modification.
    observed{index}=files;changes{index}=unique(changes{index},'stable');
end
observed{index}=files;identities(index)=stamp;
sticky=changes{index};baselineLoaded=initialLoaded{index};cached=observed{index};cachedStamp=stamp;
end

function value=loadedDefinition(root,path,loaded)
full=normalizePaths(string(fullfile(root,path)));value=any(loaded==full);
owner=regexp(char(path),'^(.*?/@[^/]+)(?:/|$)','tokens','once');
if ~isempty(owner)
    prefix=normalizePaths(string(fullfile(root,owner{1})))+"/";
    value=value||any(startsWith(loaded,prefix));
end
end

function value=classSource(text)
lines=splitlines(string(text));value=false;block=false;
for rawLine=reshape(lines,1,[])
    line=strtrim(rawLine);
    if strlength(line)==0,continue;end
    if line=="%{",block=true;continue;end
    if line=="%}",block=false;continue;end
    if block||startsWith(line,"%"),continue;end
    line=erase(line,char(65279));value=~isempty(regexp(char(line),'^classdef\>','once'));return;
end
end

function value=normalizePaths(value)
value=replace(string(value),'\','/');if ispc,value=lower(value);end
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
