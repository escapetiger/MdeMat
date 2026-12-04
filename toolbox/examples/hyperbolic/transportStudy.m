function result = transportStudy(options)
%TRANSPORTSTUDY Solve u_t+a.grad(u)=0 or retain the original spatial study.
% dimension selects 1D/2D/3D; boundary is periodic or prescribed inflow.
% The harmonic data use amplitude(1)*cos(k*x)+amplitude(2)*sin(k*x).
% The discontinuous preset retains the original unit-box periodic extension
% and numeric-reference files; it requires experiment="simulation".
% domainBounds=[a1,b1,...] is the physical box, and waveNumbers is the
% inverse-length wave vector. Empty values select the preset's fundamental mode.
% experiment="space" reports combined space/time error, not isolated order.
% outputFile/referenceFile/saveAsRef apply only to the discontinuous preset.
% levels applies only to space; simulation assesses one level.
% plotInterval or plotTimes controls physical observation; neither changes dt.
arguments
    options.experiment (1,1) string {mustBeMember(options.experiment,["simulation","space"])}
    options.dataPreset (1,1) string {mustBeMember(options.dataPreset,["harmonic","discontinuous"])}
    options.boundary (1,1) string {mustBeMember(options.boundary,["periodic","inflow"])}
    options.outputFile (1,1) string
    options.referenceFile (1,1) string
    options.saveAsRef (1,1) logical
    options.plot (1, 1) logical
    options.outputDirectory (1, 1) string
    options.overwrite (1, 1) logical
    options.method (1,1) string {mustBeMember(options.method,["auto","uwdg","sldg"])}
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.meshGrading (1,:) double {mustBeReal,mustBeFinite,mustBePositive}
    options.dimension (1,1) double {mustBeMember(options.dimension,1:3)}
    options.integrator (1,1) string {mustBeMember(options.integrator,["auto","be","bdf2","bdf3","sdirk2","sdirk3","exrk4","ssprk3"])}
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.frameRate (1,1) double {mustBeReal,mustBePositive}
    options.plotTimes (1,:) double {mustBeReal,mustBeFinite}
    options.plotInterval double {mustBeReal,mustBeFinite,mustBePositive,mustBeScalarOrEmpty}
    options.resolution (1,:) double {mustBeInteger,mustBePositive,mustBeFinite,mustBeNonempty}
    options.degree (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.levels (1,1) double {mustBeInteger,mustBePositive,mustBeFinite}
    options.domainBounds (1,:) double {mustBeReal,mustBeFinite}
    options.xBasisType (1,1) string {mustBeMember(options.xBasisType,["nodal","modal"])}
    options.xBasisPattern (1,1) string {mustBeMember(options.xBasisPattern,["P","Q"])}
    options.verbose (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.analysisPoints (1,1) double {mustBeInteger,mustBeFinite,mustBePositive}
    options.finalTime (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.dt double {mustBeScalarOrEmpty,mustBeReal,mustBeFinite,mustBePositive}
    options.cfl double {mustBeScalarOrEmpty,mustBeReal,mustBeFinite,mustBePositive}
    options.ckptTimeStamps (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.waveNumbers (1,:) double {mustBeReal,mustBeFinite,mustBePositive}
    options.advection (1,:) double {mustBeReal,mustBeFinite,mustBeNonempty}
    options.amplitude (1,2) double {mustBeReal,mustBeFinite}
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

if options.dataPreset~="discontinuous"
    assert(strlength(options.outputFile)==0&&strlength(options.referenceFile)==0&&~options.saveAsRef, ...
        'mdemat:example:DataPreset','outputFile/referenceFile/saveAsRef apply only to the discontinuous preset.');
else
    assert(isequal(options.amplitude,[0,1]),'mdemat:example:DataPreset', ...
        'The discontinuous preset has fixed wave amplitudes; keep amplitude=[0,1].');
end


physical=mdematstudy.waveData(options);
options.domainBounds=physical.Bounds;options.waveNumbers=physical.WaveNumbers;
% Legacy length remains internal model/checkpoint data, never a public control.
options.domainLength=physical.LegacyLength;
if options.dataPreset=="discontinuous"
    assert(options.experiment=="simulation",'mdemat:example:DiscontinuousStudy', ...
        'The discontinuous preset is a simulation/reference benchmark; use a smooth preset for this convergence study.');
    assert(isequal(options.domainBounds,repmat([0,1],1,options.dimension)), ...
        'mdemat:example:DiscontinuousDomain','The preserved discontinuous reference uses the unit box.');
    result=runDiscontinuousTransport(options,optionInfo);
else
    result=runTransportStudy(options,optionInfo);
end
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
