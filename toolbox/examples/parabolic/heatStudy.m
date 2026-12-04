function result = heatStudy(options)
%HEATSTUDY Solve u_t-div(K*grad(u))=0 with periodic or Dirichlet boundaries.
% dimension selects 1D/2D/3D. Harmonic data use the selected sine/cosine
% amplitudes and exact tensor-dependent decay. The rest preset starts at zero
% with unit data on lower box faces and zero data on upper faces; its table
% contains interlevel differences, not errors against an invented exact field.
% domainBounds=[a1,b1,...] is the physical box; waveNumbers has inverse-length
% units. Empty values select the original preset's box and fundamental wave.
% experiment="simulation" assesses one level; "space" refines the mesh.
% plotInterval or plotTimes schedules observation without changing the step.
% General Neumann/Robin/mixed reaction-diffusion studies use diffusionStudy.
arguments
    options.experiment (1,1) string {mustBeMember(options.experiment,["simulation","space"])}
    options.dataPreset (1,1) string {mustBeMember(options.dataPreset,["harmonic","rest"])}
    options.boundary (1,1) string {mustBeMember(options.boundary,["periodic","dirichlet"])}
    options.plot (1, 1) logical
    options.outputDirectory (1, 1) string
    options.overwrite (1, 1) logical
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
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
    options.xPenaltyType (2,2) cell
    options.waveNumbers (1,:) double {mustBeReal,mustBeFinite,mustBePositive}
    options.amplitude (1,2) double {mustBeReal,mustBeFinite}
    options.diffusion double {mustBeReal,mustBeFinite}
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


if options.dataPreset=="rest"
    assert(all(mod(options.resolution,2)==0)&&all(options.resolution>=2), ...
        'mdemat:example:SelfComparisonResolution', ...
        'The rest preset compares an assessed fine mesh with its half-sized coarse mesh; use positive even resolution counts.');
    assert(isequal(options.amplitude,[0,1]),'mdemat:example:DataPreset', ...
        'The rest preset has no harmonic amplitude; keep amplitude=[0,1].');
    assert(isempty(options.waveNumbers),'mdemat:example:DataPreset', ...
        'The rest preset has no wave number; leave waveNumbers empty.');
end
physical=mdematstudy.waveData(options);
options.domainBounds=physical.Bounds;options.waveNumbers=physical.WaveNumbers;
% Legacy length remains internal model/checkpoint data, never a public control.
options.domainLength=physical.LegacyLength;
result=runHeatStudy(options,optionInfo);
result.Details.PhysicalData=rmfield(physical,'LegacyLength');
if options.experiment=="simulation"
    result.Experiment="simulation";
    if isstruct(result.Report)
        result.Report.ScientificStatus="SINGLE_CASE_MEASURED";
        if options.dataPreset=="rest",result.Report.ScientificStatus="SINGLE_CASE_SELF_COMPARISON";end
    end
    for key=string(fieldnames(result.Tables)).'
        result.Tables.(key).Properties.UserData.Interpretation= ...
            'One assessed level; the reported error is not a convergence order.';
        if options.dataPreset=="rest"
            result.Tables.(key).Properties.UserData.Interpretation= ...
                'One assessed level; interlevel differences without an analytic reference are not absolute solution errors or a convergence order.';
        end
    end
end
end
