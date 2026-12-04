function [parameters,conflicts]=reconcileExampleParameters(previous,current,parameters)
%RECONCILEEXAMPLEPARAMETERS Retain explicit overrides across default changes.
% Omitted values inherit the newly read defaults/file; equal explicit values
% are still user choices and must never be replaced by an equality guess.
conflicts=strings(0,1);
oldNames=string({previous.Parameters.Name});newNames=string({current.Parameters.Name});
for name=reshape(string(fieldnames(parameters)),1,[])
    if ~ismember(name,newNames)
        conflicts(end+1,1)="Option "+name+" was removed from source. Its explicit edit is retained; clear Use to discard it.";continue;
    end
    old=find(oldNames==name,1);new=find(newNames==name,1);
    if ~isempty(old)&&any(previous.Parameters(old).Kind~=current.Parameters(new).Kind| ...
            previous.Parameters(old).Shape~=current.Parameters(new).Shape)
        conflicts(end+1,1)="The type or shape contract changed for option "+name+". Review its retained value.";
    end
    item=current.Parameters(new);
    if ~isempty(item.Choices)&&isstring(parameters.(name))&&~all(ismember(parameters.(name),string(item.Choices)),'all')
        conflicts(end+1,1)="The retained value for option "+name+" is no longer an allowed choice.";
    end
end
for item=current.Parameters
    if item.Required&&~isfield(parameters,item.Name)
        conflicts(end+1,1)="New required option "+item.Name+" must be supplied before running.";
    end
end
end
