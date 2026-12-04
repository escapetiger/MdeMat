function output=progressObservation(operation,value)
%PROGRESSOBSERVATION Scoped passive listeners; no numerical objects are stored.
persistent state
output={};
if isempty(state)
    % A scope may be destroyed after MATLAB has cleared this function.
    if ismember(operation,{'remove','release'}),return;end
    state=struct('Entries',struct('Id',{},'Callback',{}),'NextId',0,'Publishing',false);
end
switch operation
    case 'add'
        candidate=state;candidate.NextId=candidate.NextId+1;
        candidate.Entries(end+1)=struct('Id',candidate.NextId,'Callback',value);
        state=candidate;output=candidate.NextId;
    case 'remove'
        position=find([state.Entries.Id]==value,1);
        if isempty(position),return;end
        % Commit complete records before releasing removed callback closures.
        % Their shared workspace can itself own a scope and reenter removal.
        candidate=state;candidate.Entries(position)=[];state=candidate;
    case 'publish'
        if state.Publishing || isempty(state.Entries),return;end
        state.Publishing=true;guard=onCleanup(@()progressObservation('release',[])); %#ok<NASGU>
        selected=[state.Entries.Id];
        for id=selected
            position=find([state.Entries.Id]==id,1);
            if isempty(position)||isempty(state.Entries(position).Callback),continue;end
            callback=state.Entries(position).Callback;
            try
                callback(value);
            catch failure
                output{end+1}=failure; %#ok<AGROW>
                position=find([state.Entries.Id]==id,1);
                if ~isempty(position)
                    candidate=state;candidate.Entries(position).Callback=[];state=candidate;
                end
            end
        end
    case 'release'
        state.Publishing=false;
    otherwise
        error('mdemat:analyze:ProgressObserver','Unknown observation operation.');
end
end
