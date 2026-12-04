classdef RunProgressMonitor < mdemat.utils.analyze.ProgressMonitor
    %RUNPROGRESSMONITOR Controller phase observations with model identity labels.
    %   The base owns timing, reported accepted points, error containment and
    %   terminal immutability. Labels are values, never numerical owners.
    properties (SetAccess = private)
        Scheme
        Integrator
    end
    methods
        function obj=RunProgressMonitor(settings,options)
            arguments
                settings (1,1) struct
                options.initialTime double {mustBeScalarOrEmpty,mustBeFinite,mustBeReal} = []
                options.finalTime double {mustBeScalarOrEmpty,mustBeFinite,mustBeReal} = []
                options.scheme (1,1) string = ""
                options.integrator (1,1) string = ""
                options.clock = []
                options.memorySampler = @mdemat.utils.analyze.memorySnapshot
            end
            obj@mdemat.utils.analyze.ProgressMonitor(settings, ...
                initialTime=options.initialTime,finalTime=options.finalTime, ...
                phases=controllerPhases(), ...
                workPhase="Integration",clock=options.clock,memorySampler=options.memorySampler);
            obj.Scheme=options.scheme;obj.Integrator=options.integrator;
        end
    end
    methods (Sealed)
        function bindController(obj,scheme,integrator,interval)
            %BINDCONTROLLER Bind value identity on the original fresh owner.
            arguments
                obj (1,1) mdemat.custom.execution.RunProgressMonitor
                scheme (1,1) string
                integrator (1,1) string
                interval
            end
            assert(obj.IsFresh,'mdemat:execution:RuntimeAlreadyUsed', ...
                'Explicitly reset a caller-owned monitor before another run.');
            nextScheme=label(obj.Scheme,scheme);nextIntegrator=label(obj.Integrator,integrator);
            obj.bindRun(controllerPhases(),"Integration",interval);
            obj.Scheme=nextScheme;obj.Integrator=nextIntegrator;
        end
    end
    methods (Access = protected)
        function report=decorateReport(obj,report)
            report.Schema='MdeMat.runReport';
            report.Scheme=char(obj.Scheme);report.Integrator=char(obj.Integrator);
        end
    end
end
function phases=controllerPhases()
phases=["Initialization","PreStep","Integration","PostStep","Visualization", ...
    "Analysis","Checkpoint","Finalization","Reporting","Other"];
end
function value=label(declared,requested)
assert(~ismissing(declared) && ~ismissing(requested),'mdemat:execution:RuntimeIdentity', ...
    'Observation identities cannot be missing.');
if strlength(declared)>0 && strlength(requested)>0 && declared~=requested
    error('mdemat:execution:RuntimeIdentity','The supplied monitor declares a different controller identity.');
end
if strlength(requested)>0,value=requested;else,value=declared;end
end
