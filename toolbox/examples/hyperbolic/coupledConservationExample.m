function result=coupledConservationExample(options)
%COUPLEDCONSERVATIONEXAMPLE Two coupled characteristic fields on selectable actual meshes.
%   A private numerical helper owns the solve, exact reference and output contract.
%   plot=true shows each field in its own Figure with the actual mesh.
arguments
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.dimension (1,1) double {mustBeMember(options.dimension,1:3)}
    options.resolution (1,1) double {mustBeInteger,mustBeFinite,mustBePositive}
    options.degree (1,1) double {mustBeInteger,mustBeFinite,mustBeNonnegative}
    options.finalTime (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.cfl double {mustBeScalarOrEmpty,mustBeReal,mustBeFinite,mustBePositive}
    options.integrator
    options.plot (1,1) logical
    options.outputDirectory (1,1) string
    options.overwrite (1,1) logical
    options.frameRate (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.maxBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource}
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.plotTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.plotInterval double {mustBeReal,mustBeFinite,mustBePositive,mustBeScalarOrEmpty}
    options.configFile (1,1) string
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU> Scoped shared example helper.
addpath(fileparts(fileparts(mfilename('fullpath'))));
result=runConservationCase(options,"linear-system",optionInfo);
result.Details.Options=optionInfo;
end
