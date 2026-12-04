function factory=exampleTestFactory(entry)
%EXAMPLETESTFACTORY Resolve an original recipe identity to its real public API.
% Historical recipe names remain data in regression parameters, never callable
% production aliases. exampleTestOptions preserves their independent defaults.
[~,entry]=fileparts(string(entry));
[id,~]=mdemat.application.experiment.migrateSavedExample(entry,struct());
factory=str2func(char(id));
end
