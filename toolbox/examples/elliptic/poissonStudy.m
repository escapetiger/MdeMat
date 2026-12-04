function result = poissonStudy(options)
%POISSONSTUDY Solve -Delta u=f, or measure its spatial discretization error.
% dimension selects 1D/2D/3D; boundary selects periodic or Dirichlet data.
% dataPreset="sine" uses sin(k*x); "affine-sine" adds .1+.2*k*x and
% therefore requires Dirichlet boundaries. domainBounds=[a1,b1,...] gives
% physical intervals; waveNumbers gives one inverse-length wave number per
% axis. Empty values use the selected data's declared box and fundamental mode.
% experiment="simulation" measures one solve; "space" refines the mesh.
% Neumann/Robin/mixed anisotropic studies remain available in ellipticStudy.
arguments
    options.experiment (1,1) string {mustBeMember(options.experiment,["simulation","space"])}
    options.dataPreset (1,1) string {mustBeMember(options.dataPreset,["sine","affine-sine"])}
    options.boundary (1,1) string {mustBeMember(options.boundary,["periodic","dirichlet"])}
    options.plot (1, 1) logical
    options.outputDirectory (1, 1) string
    options.overwrite (1, 1) logical
    options.method (1,1) string {mustBeMember(options.method,["auto","pdg","ldg"])}
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.dimension (1,1) double {mustBeMember(options.dimension,1:3)}
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.resolution (1,:) double {mustBeInteger,mustBePositive,mustBeFinite,mustBeNonempty}
    options.degree (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.levels (1,1) double {mustBeInteger,mustBePositive,mustBeFinite}
    options.domainBounds (1,:) double {mustBeReal,mustBeFinite}
    options.xBasisType (1,1) string {mustBeMember(options.xBasisType,["nodal","modal"])}
    options.xBasisPattern (1,1) string {mustBeMember(options.xBasisPattern,["P","Q"])}
    options.verbose (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.analysisPoints (1,1) double {mustBeInteger,mustBeFinite,mustBePositive}
    options.xPenaltyType (2,2) cell
    options.waveNumbers (1,:) double {mustBeReal,mustBeFinite,mustBePositive}
    options.configFile (1,1) string
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU>
addpath(fileparts(fileparts(mfilename('fullpath'))));
if options.experiment=="simulation"
    optionInfo.AppliedPolicy=struct('RequestedLevels',options.levels, ...
        'AssessedLevels',1,'Reason','levels applies only to a spatial study');
    options.levels=1;optionInfo.Effective.levels=1;
end

physical=mdematstudy.waveData(options);
options.domainBounds=physical.Bounds;options.waveNumbers=physical.WaveNumbers;
% Legacy length remains internal model/checkpoint data, never a public control.
options.domainLength=physical.LegacyLength;
assert(options.dataPreset~="affine-sine"||options.boundary~="periodic", ...
    'mdemat:example:PeriodicReference','The affine-sine stationary reference is not a periodic solution.');
result=runPoissonStudy(options,optionInfo);
result.Details.PhysicalData=rmfield(physical,'LegacyLength');
if options.experiment=="simulation"
    result.Experiment="simulation";
    if isstruct(result.Report),result.Report.ScientificStatus="SINGLE_CASE_MEASURED";end
    for key=string(fieldnames(result.Tables)).'
        result.Tables.(key).Properties.UserData.Interpretation= ...
            'One physical solve; the reported error is not a convergence order.';
    end
end
end
