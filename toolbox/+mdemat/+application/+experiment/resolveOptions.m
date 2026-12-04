function [values,info]=resolveOptions(entryFile,provided)
%RESOLVEOPTIONS Defaults < personal data file < explicit named options.
% Entry declarations omit native defaults so isfield retains genuine caller
% intent, including an explicit [] or a value equal to the source default.
arguments
    entryFile (1,1) string
    provided (1,1) struct = struct()
end
if ~endsWith(entryFile,'.m'),entryFile=entryFile+".m";end
source=mdemat.application.experiment.inspectExampleSource(entryFile);
[values,info]=resolveOptionsFromSource(source,provided);
end
