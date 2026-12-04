function record = processError(failure)
%PROCESSERROR Preserve exception information as non-executable values.
causes=cell(size(failure.cause));
for k=1:numel(causes),causes{k}=processError(failure.cause{k});end
record=struct('Identifier',failure.identifier,'Message',failure.message, ...
    'Stack',failure.stack,'Causes',{causes});
end
