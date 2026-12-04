function options = radiationAngularOptions(parameters,defaults)
%RADIATIONANGULAROPTIONS Validate explicit angular-study controls.
callerPath=path;supportPath=onCleanup(@()path(callerPath)); %#ok<NASGU>
addpath(fullfile(fileparts(mdemat.utils.environment.toolboxRoot()),'tests','helpers','methodDemos'));
options = radiationOptions(parameters);
[study,options] = methodsupport.studyParameters(options,defaults);
assert(isempty(fieldnames(options.Research)), ...
    'mdemat:examples:AngularResearch','Angular studies accept research.study, with no spatial config.');
names = fieldnames(study);
for k=1:numel(names),options.(names{k})=study.(names{k});end
validateattributes(options.ReferencePoints,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(options.Verbose,{'logical'},{'scalar'});
if isfield(options,'Dofs')
    validateattributes(options.Dofs,{'numeric'},{'row','integer','positive','nonempty','finite'});
else
    validateattributes(options.ModalOrders,{'numeric'},{'row','integer','positive','nonempty','finite'});
    validateattributes(options.NodalDofs,{'numeric'},{'row','integer','positive','nonempty','finite'});
    validateattributes(options.HybridConfigurations,{'numeric'},{'2d','ncols',2,'integer','positive','nonempty','finite'});
    validateattributes(options.Kappa,{'numeric'},{'scalar','real','finite','positive'});
end
options.MakePlots = options.Plot;
if options.Smoke,options.Verbose=false;end
end
