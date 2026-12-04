function result=femConvergenceExample(options)
%FEMCONVERGENCEEXAMPLE Quiet actual FEM refinement study; explicit exact export.
%   Default execution returns measurements and writes nothing. outputDirectory="fem-output"
%   exports the exact primitive Measurements/Summary tables with readable CSV
%   and a final manifest via utils.io.writeTables. Failed scientific cases
%   are retained and, if writing, exported before failOnFailure is applied.
%   caseIds selects named diagnostics; omission runs every representative case.
%   levels3D=[] uses CG [4,6,8], RT/N1 [2,3,4]. An explicit vector overrides
%   both; case records retain all initial and adaptively resolved levels.
arguments
    options.outputDirectory (1,1) string = ""
    options.overwrite (1,1) logical = false
    options.caseIds (1,:) string = strings(1,0)
    options.levels (1,:) double = [2,4,8]
    options.levels3D (1,:) double = []
    options.maxExtraRefinements (1,1) double = 2
    options.maxGlobalDofs (1,1) double = 12000
    options.maxInfSupDofs (1,1) double = 2500
    options.solverTolerance (1,1) double = 1e-11
    options.failOnFailure (1,1) logical = true
    options.plot (1,1) logical = false
    options.smoke (1,1) logical = false
    options.research (1,1) struct = struct()
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])} = "structured"
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite} = 0
end
% The study retains all theory targets and accepted refinement levels.
options=bindFixtureOptions(options,options,struct(),{'levels','levels3D','maxExtraRefinements', ...
    'maxGlobalDofs','maxInfSupDofs','solverTolerance','meshSeed'});
if options.smoke
    options.plot=false;options.outputDirectory="";
    % A separate smoke contract samples one complete three-level study;
    % ordinary execution still runs every compatible representative family.
    if isempty(options.caseIds),options.caseIds="cg_triangle_p1";end
end
report=mdemat.application.femConvergence(meshType=options.meshType,meshSeed=options.meshSeed,caseIds=options.caseIds,levels=options.levels,levels3D=options.levels3D, ...
    maxExtraRefinements=options.maxExtraRefinements,maxGlobalDofs=options.maxGlobalDofs, ...
    maxInfSupDofs=options.maxInfSupDofs,solverTolerance=options.solverTolerance,failOnFailure=false,verbose=false);
manifest=struct();
if strlength(options.outputDirectory)>0
    metadata=struct('MeshType',options.meshType,'MeshSeed',options.meshSeed, ...
        'SelectedCaseIds',report.SelectedCaseIds,'ExcludedCases',report.ExcludedCases, ...
        'Scope',report.InfSupScope,'RateMargin',report.RateMargin, ...
        'RequiredFinalIntervals',report.RequiredFinalIntervals,'Passed',report.Passed,'MATLAB',report.MATLAB);
    manifest=mdemat.utils.io.writeTables(options.outputDirectory,report.Tables,prefix="fem_convergence", ...
        metadata=metadata,overwrite=options.overwrite,createDirectory=true);
end
visualization=[];
if options.plot
    visualization=mdemat.utils.visual.createFigure(name="FEM convergence");
    axesHandle=axes(visualization);hold(axesHandle,'on');
    for item=report.Cases
        rows=item.Measurements;valid=isfinite([rows.L2])&[rows.L2]>0;
        if any(valid),loglog(axesHandle,[rows(valid).H],[rows(valid).L2],'-o','DisplayName',item.Id);end
    end
    set(axesHandle,'XScale','log','YScale','log');xlabel(axesHandle,'h');ylabel(axesHandle,'L2 error');
    if ~isempty(axesHandle.Children),legend(axesHandle,'show','Interpreter','none');end
end
result=mdemat.common.execution.exampleResult("fem","accuracy",options.meshType, ...
    tables=report.Tables,report=report,manifest=manifest,visualization=visualization);
if ~report.Passed&&options.failOnFailure
    failed=find([report.Summary.Status]=="failed",1);
    error('mdemat:example:FemConvergence','%d refinement cases failed. First %s: %s',report.FailedCases,report.Summary(failed).CaseId,report.Summary(failed).Reason);
end
end

function config=bindFixtureOptions(config,public,defaults,keys)
% Development-only policy adapters are not installed numerical APIs.
callerPath=path;guard=onCleanup(@()path(callerPath)); %#ok<NASGU>
addpath(fullfile(fileparts(mdemat.utils.environment.toolboxRoot()),'tests','helpers','methodDemos'));
config=methodsupport.studyConfig(config,methodsupport.exampleOptions(public),defaults,keys);
end
