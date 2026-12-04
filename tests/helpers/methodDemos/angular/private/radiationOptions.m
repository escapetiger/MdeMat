function options = radiationOptions(parameters)
%RADIATIONOPTIONS Bind public example policy to the retained model controls.
callerPath=path;supportPath=onCleanup(@()path(callerPath)); %#ok<NASGU>
addpath(fullfile(fileparts(mdemat.utils.environment.toolboxRoot()),'tests','helpers','methodDemos'));
options = methodsupport.exampleOptions(parameters);
options.MeshType = parameters.meshType;
options.MeshSeed = parameters.meshSeed;
options.BeforeFigures = findall(groot,'Type','figure');
end
