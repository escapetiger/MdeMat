function result=porousMediumExample(options)
%POROUSMEDIUMEXAMPLE Cubic porous-medium Barenblatt spreading.
%   u_t=(u^3)_xx on [-5,5], with the m=3 Barenblatt profile at t=1
%   as initial data. The support must stay strictly inside the domain.
%   Select either supported actual mesh; plot=true displays the physical
%   field with its mesh. dt=[] uses the original explicit stability estimate.
arguments
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.resolution (1,1) double {mustBeInteger,mustBePositive}
    options.degree (1,1) double {mustBeInteger,mustBePositive}
    options.finalTime (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.dt double {mustBeScalarOrEmpty,mustBeReal,mustBeFinite,mustBePositive}
    options.integrator
    options.plot (1,1) logical
    options.outputDirectory (1,1) string
    options.overwrite (1,1) logical
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.plotTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.plotInterval double {mustBeReal,mustBeFinite,mustBePositive,mustBeScalarOrEmpty}
    options.configFile (1,1) string
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath));
addpath(fileparts(fileparts(mfilename('fullpath'))));
result=runPotentialDiffusionCase(options,"porous-medium",optionInfo);
end
