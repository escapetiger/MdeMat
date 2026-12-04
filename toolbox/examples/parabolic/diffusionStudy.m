function result=diffusionStudy(options)
%DIFFUSIONSTUDY Problem-specific accuracy, boundary and timing studies.
%   Uses the shared original manufactured-problem study with the fixed
%   mathematical problem "diffusion". See the example catalog for its scope.
arguments
    options.experiment (1,1) string {mustBeMember(options.experiment,["space","time","joint","boundary","benchmark"])}
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.dimension (1,1) double {mustBeMember(options.dimension,1:3)}
    options.resolution (1,1) double {mustBeInteger,mustBePositive,mustBeFinite}
    options.levels (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.levels,2),mustBeFinite}
    options.degree (1,1) double {mustBeInteger,mustBePositive,mustBeFinite}
    options.method (1,1) string {mustBeMember(options.method,["auto","h1","ldg"])}
    options.boundary (1,1) string {mustBeMember(options.boundary,["periodic","dirichlet","neumann","robin","mixed"])}
    options.finalTime (1,1) double {mustBePositive,mustBeFinite}
    options.dt (1,1) double {mustBePositive,mustBeFinite}
    options.timeMethod (1,1) string {mustBeMember(options.timeMethod,["auto","be","sdirk3"])}
    options.couplingExponent (1,1) double {mustBePositive,mustBeFinite}
    options.controlFraction (1,1) double {mustBePositive,mustBeLessThan(options.controlFraction,1),mustBeFinite}
    options.repetitions (1,1) double {mustBeInteger,mustBePositive,mustBeFinite}
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource}
    options.codeVersion (1,1) string
    options.plot (1,1) logical
    options.outputDirectory (1,1) string
    options.overwrite (1,1) logical
    options.plotTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.plotInterval double {mustBeReal,mustBeFinite,mustBePositive,mustBeScalarOrEmpty}
    options.configFile (1,1) string
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath));
addpath(fileparts(fileparts(mfilename('fullpath'))));
result=mdematstudy.pdeStudy("diffusion",options);
result.Details.Options=optionInfo;
end
