function block=localMatrixBlock(test,trial,values,options)
%LOCALMATRIXBLOCK Bind physical-dual local blocks to spaces and paired cells.
arguments
    test
    trial
    values {mustBeNumeric}
    options.testElements {mustBeInteger}
    options.trialElements {mustBeInteger}
    options.testDofs {mustBeInteger} = (1:test.NLocalDofs).'
    options.trialDofs {mustBeInteger} = (1:trial.NLocalDofs).'
end
if isfield(options,'testElements'),left=options.testElements(:);else,left=[];end
if isfield(options,'trialElements'),right=options.trialElements(:);else,right=[];end
if ~isfield(options,'testElements')&&~isfield(options,'trialElements')
    left=(1:test.NMeshElements).';right=(1:trial.NMeshElements).';
elseif ~isfield(options,'testElements')
    left=right;
elseif ~isfield(options,'trialElements')
    right=left;
end
assert(numel(left)==numel(right),'mdemat:common:fem:scatterMatrix:InvalidInput','Paired cell counts must agree.');
block=struct('Values',values,'BasisConvention',"physicalDual", ...
    'TestSpaceId',test.Identity,'TrialSpaceId',trial.Identity, ...
    'TestElements',left,'TrialElements',right, ...
    'TestDofs',options.testDofs(:),'TrialDofs',options.trialDofs(:));
end
