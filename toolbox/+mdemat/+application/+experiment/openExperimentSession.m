function record=openExperimentSession(request,options)
%OPENEXPERIMENTSESSION Preserve a configuration in an independent MATLAB.
% No shell, clear classes or caller-workspace mutation is used. launch=false
% prepares the exact same bootstrap for review or automated verification.
arguments
    request (1,1) struct
    options.launch (1,1) logical = true
    options.workerThreads (1,1) double {mustBePositive,mustBeInteger,mustBeFinite,mustBeLessThanOrEqual(options.workerThreads,256)} = 1
    options.maxPlotPoints (1,1) double {mustBeInteger,mustBeInRange(options.maxPlotPoints,16,200000)} = 12000
    options.frameRate (1,1) double {mustBeFinite,mustBePositive,mustBeLessThanOrEqual(options.frameRate,60)} = 20
    options.visualizationFraction (1,1) double {mustBeFinite,mustBeInRange(options.visualizationFraction,.01,1)} = 1
    options.scaleMode (1,1) string {mustBeMember(options.scaleMode,["auto","expand"])} = "expand"
end
request=mdemat.application.experiment.validateRequest(request.Id,request.Parameters);
directory=tempname;mkdir(directory);
configuration=fullfile(directory,'experiment.json');bootstrap=fullfile(directory,'openExperiment.m');
root=mdemat.utils.environment.toolboxRoot();
mdemat.utils.io.writeRecord(configuration,struct('Schema','MdeMat.experimentConfiguration', ...
    'Version','1.0.0','OptionsSchema','flat','Example',request.Id,'Parameters',request.Parameters, ...
    'Execution',struct('WorkerThreads',options.workerThreads, ...
    'MaxPlotPoints',options.maxPlotPoints,'FrameRate',options.frameRate, ...
    'VisualizationFraction',options.visualizationFraction,'ScaleMode',options.scaleMode)));
text="addpath('"+literal(root)+"');"+newline+"rehash path"+newline+ ...
    "mdematSourceRoot=replace(string(mdemat.utils.environment.toolboxRoot()),'\','/');"+newline+ ...
    "mdematExpectedRoot=replace("""+replace(string(root),'"','""')+""",'\','/');"+newline+ ...
    "if ispc,mdematSourceRoot=lower(mdematSourceRoot);mdematExpectedRoot=lower(mdematExpectedRoot);end"+newline+ ...
    "assert(mdematSourceRoot==mdematExpectedRoot,'mdemat:experiment:SessionShadowed','A startup source shadows the requested toolbox.');"+newline+ ...
    "mdematExperiment=mdemat.experiments();"+newline+ ...
    "mdematExperiment.loadConfiguration('"+literal(configuration)+"');"+newline;
stream=fopen(bootstrap,'w','n','UTF-8');
if stream<0,error('mdemat:experiment:SessionFile','Cannot create the new-session bootstrap.');end
guard=onCleanup(@()fclose(stream));fwrite(stream,unicode2native(text,'UTF-8'),'uint8');clear guard
if ispc
    executable=string(fullfile(matlabroot,'bin','win64','MATLAB.exe'));
    if ~isfile(executable),executable=string(fullfile(matlabroot,'bin','matlab.exe'));end
else
    executable=string(fullfile(matlabroot,'bin','matlab'));
end
record=struct('Version','1.0.0','Directory',string(directory),'Configuration',string(configuration), ...
    'Bootstrap',string(bootstrap),'Executable',string(executable),'Launched',false);
if ~options.launch,return;end
if ~usejava('jvm'),error('mdemat:experiment:SessionUnavailable','A new session requires the MATLAB JVM. You can run %s manually.',bootstrap);end
argumentsList=java.util.ArrayList();
for argument=[executable,"-desktop","-r","run('"+literal(bootstrap)+"')"]
    argumentsList.add(java.lang.String(char(argument)));
end
builder=java.lang.ProcessBuilder(argumentsList);builder.redirectErrorStream(true);
builder.redirectOutput(java.io.File(fullfile(directory,'session.log')));
builder.start();record.Launched=true;
end
function output=literal(input)
output=replace(string(input),"'","''");
end
