function result=heatConservationStudy(options)
%HEATCONSERVATIONSTUDY Periodic heat mode with DoC-LDG mass diagnostics.
%   u_t=0.1*u_xx on [0,1], u(x,0)=1+0.2*sin(2*pi*x).
%   The exact decaying mode measures physical error and conservation.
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
result=runPotentialDiffusionCase(options,"smooth",optionInfo);
end
