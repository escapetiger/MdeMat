function result = RuntimeReports(options)
%RUNTIMEREPORTS Observe bounded public and Scheme solves using value reports.
%   R=RuntimeReports() runs two tiny problems silently, without figures/files.
%   RuntimeReports(displayProgress=true,sampleMemory=true) prints progress and
%   samples the current MATLAB process. An explicit outputDirectory opts into
%   a primitive JSON record; overwrite is false unless explicitly requested.
%
%   Public solveDiffusion/solveAdvection/solvePoisson accept runtime=struct(...)
%   or an actual ProgressMonitor. This guide passes the actual owner for the
%   public solve. Subclasses can replace protected sampleMemory/writeProgress
%   or add value metadata through decorateReport; observation values remain
%   protected by the base lifecycle. Reuse requires an explicit reset.
%   An empty runtime (the public default) creates no observer or memory sample.
%   A supplied struct can use Level=0/1/2, UpdateInterval, MemoryInterval,
%   MemoryEnabled, Callback, File and Style="lines"/"replace". Level=0 silences
%   text; an explicitly supplied Callback still receives plain value snapshots.
%   Scheme.setObservation('runtime',patch) changes observation independently
%   of frozen numerical configuration. Scheme.run returns [state,RunReport];
%   Scheme.converge returns [state,tables,StudyReport] with every actual level.
%
%   Status/AcceptedStep/Time describe accepted work. Progress and ETA use the
%   current accepted-time segment; a resumed segment starts at its restored
%   time. ETA is an estimate, unavailable before progress or for a static solve.
%   A partial public evolution reports Runtime.Status='PARTIAL' and
%   CompletedHorizon=false. Public Runtime covers the ODE segment; spatial
%   AssemblySeconds is reported separately. Scheme reports include its whole
%   run, split into exclusive StageSeconds. KernelTimers describe intervals
%   inside those stages: never add their total to StageSeconds again.
%
%   Memory.SampledMaxBytes is a sampled maximum for the entire MATLAB process,
%   not an actual peak or task-exclusive allocation. Memory.PeakMeasured is
%   false; unavailable platforms return Available=false and a Reason. Callback
%   snapshots contain no live State. This guide keeps at most sixteen, rather
%   than retaining a full state or an unbounded per-step history.
%
%   See also mdemat.application.parabolic.solveDiffusion,
%   mdemat.utils.analyze.ProgressMonitor, mdemat.utils.analyze.reportProgress,
%   mdemat.utils.analyze.memorySnapshot,
%   mdemat.utils.io.writeRecord.
arguments
    options.displayProgress (1, 1) logical = false
    options.sampleMemory (1, 1) logical = false
    options.outputDirectory (1, 1) string = ""
    options.overwrite (1, 1) logical = false
end
snapshots = struct([]);
runtime = struct('Level', double(options.displayProgress), ...
    'MemoryEnabled', options.sampleMemory, 'UpdateInterval', 0, ...
    'MemoryInterval', 0, 'Callback', @retainSnapshot);
mesh = mdemat.data.mesh.Grid.uniform([0, 1], 4);
element = mdemat.common.fem.orthotopeExpansion(1, 2, representation="nodal");
space = mdemat.common.fem.Space(mesh, element);

% u_t=u_xx, periodic constant data: two accepted backward-Euler steps.
problem = mdemat.application.parabolic.diffusionProblem(1, 1);
monitor = mdemat.utils.analyze.ProgressMonitor(runtime);
[solution, publicReport] = mdemat.application.parabolic.solveDiffusion( ...
    problem, space, mdemat.common.dae.structured.BeIntegrator(0.002), ...
    dt=0.001, runtime=monitor);
assert(monitor.IsFinished,'mdemat:guide:MonitorOwner','The selected monitor was not used by the solve.');

% -u_xx=2, u(0)=u(1)=0: the Scheme API adds a whole-run report.
config = struct('nDims', 1, 'nx', 4, 'xBBox', [0, 1], ...
    'xBasisOrder', 3, 'xBasisType', 'nodal', 'verbose', 0, ...
    'force', @(x) 2*ones(1, size(x, 2)), ...
    'bc', @(x) zeros(1, size(x, 2)));
scheme = mdemat.application.elliptic.LdgScheme(config=config);
scheme.setObservation('runtime', runtime);
[state, schemeReport] = scheme.run(mdemat.custom.execution.SpatialState(space));
result = struct('Diffusion', solution, 'PublicReport', publicReport, ...
    'PoissonDofs', state.Dofs, 'SchemeReport', schemeReport, ...
    'ProgressSnapshots', snapshots);
if strlength(options.outputDirectory) > 0
    mdemat.utils.io.writeRecord(fullfile(options.outputDirectory, 'runtime-guide.json'), ...
        result, createDirectory=true, overwrite=options.overwrite);
end

    function retainSnapshot(snapshot)
        if numel(snapshots) < 16
            snapshots(end+1) = snapshot;
        end
    end
end
