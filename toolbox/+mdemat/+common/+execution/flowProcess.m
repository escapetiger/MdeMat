function stepper=flowProcess(flows,numericalAdvance)
%FLOWPROCESS Bounded preparation/capture/release for a composed numerical action.
%   Numerical ordering belongs to the supplied actual algorithm. This backend
%   owns no method selection, physical equation, stage or accepted clock.
arguments
    flows (1,:) cell
    numericalAdvance (1,1) function_handle
end
for k=1:numel(flows)
    flows{k}=validateProcess(flows{k},{}, ...
        {'Advance','ApplySubflow','Prepare','Capture','Release','Mutable', ...
        'SupportsRejection','WorkValueSafe','StateValueSafe'});
end
mutable=any(cellfun(@(s)isfield(s,'Mutable')&&s.Mutable,flows));
transactional=~mutable&&all(cellfun(@(s)isfield(s,'SupportsRejection')&&s.SupportsRejection,flows));
stepper=struct('Advance',@advance,'Prepare',@prepare, ...
    'Release',@release,'Mutable',mutable,'SupportsRejection',transactional);
canCaptureResources=all(cellfun(@(s)~isfield(s,'Release')|| ...
    isfield(s,'Capture')||(isfield(s,'WorkValueSafe')&&s.WorkValueSafe),flows));
if canCaptureResources,stepper.Capture=@capture;end
if all(cellfun(@(s)isfield(s,'StateValueSafe')&&s.StateValueSafe,flows)),stepper.StateValueSafe=true;end

    function work = prepare(problem,y,t,memory)
        work=cell(size(flows));
        if ~isempty(memory)&&(~iscell(memory)||~isequal(size(memory),size(flows)))
            error('mdemat:execution:FlowMemory','Subflow history must match the declared factor sequence.');
        end
        completed=0;
        try
            for j=1:numel(flows)
                saved=[];if ~isempty(memory),saved=memory{j};end
                if isfield(flows{j},'Prepare'),work{j}=flows{j}.Prepare(problem,y,t,saved);
                else,work{j}=saved;end
                completed=j;
            end
            rejectSharedHandles(work);
        catch failure
            for j=completed:-1:1
                if isfield(flows{j},'Release')
                    try
                        flows{j}.Release(work{j});
                    catch cleanupFailure
                        failure=addCause(failure,cleanupFailure);
                    end
                end
            end
            rethrow(failure);
        end
    end

    function [next,nextWork,info] = advance(problem,y,ends,work)
        if ~iscell(work)||~isequal(size(work),size(flows))
            error('mdemat:execution:FlowMemory','Prepare the ordered factor workspace before stepping.');
        end
        rejectSharedHandles(work);
        [next,nextWork,info]=numericalAdvance(problem,y,ends,work);
    end

    function memory = capture(work)
        memory=cell(size(work));
        for j=1:numel(flows)
            if isfield(flows{j},'Capture')
                memory{j}=flows{j}.Capture(work{j});
            elseif (isfield(flows{j},'WorkValueSafe')&&flows{j}.WorkValueSafe)|| ...
                    (~isfield(flows{j},'Release')&&valueSafe(work{j}))
                memory{j}=work{j};
            else
                error('mdemat:execution:UnsafeFlowMemory','A subflow needs independent Capture before continuation.');
            end
        end
    end

    function release(work)
        failure=[];
        for j=numel(flows):-1:1
            if isfield(flows{j},'Release')
                try
                    flows{j}.Release(work{j});
                catch caught
                    if isempty(failure),failure=caught;else,failure=addCause(failure,caught);end
                end
            end
        end
        if ~isempty(failure),rethrow(failure);end
    end
end

function rejectSharedHandles(work)
seen={};walk(work);
    function walk(value)
        if isa(value,'handle')
            for j=1:numel(value)
                for k=1:numel(seen)
                    if isequal(value(j),seen{k})
                        error('mdemat:execution:SharedFlowWorkspace','Subflows must own distinct mutable workspaces.');
                    end
                end
                seen{end+1}=value(j);
            end
        elseif iscell(value)
            for j=1:numel(value),walk(value{j});end
        elseif isstruct(value)
            entries=struct2cell(value);for j=1:numel(entries),walk(entries{j});end
        end
    end
end
