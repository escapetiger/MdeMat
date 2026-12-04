function value=runControlRegistry(operation,input)
%RUNCONTROLREGISTRY One process-local resource, without nested closures.
persistent active generation
if isempty(generation),generation=0;active=[];end
value=[];
switch operation
    case 'get'
        value=active;
    case 'bind'
        if ~isempty(active)
            error('mdemat:execution:ControlBusy','An execution control is already bound in this process.');
        end
        generation=generation+1;active=input;value=generation;
    case 'release'
        if input==generation,active=[];end
end
end
