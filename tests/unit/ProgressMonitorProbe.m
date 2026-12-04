classdef ProgressMonitorProbe < mdemat.utils.analyze.ProgressMonitor
    %PROGRESSMONITORPROBE Real sampling/output/report specializations.
    properties (SetAccess = private)
        SampleCalls = 0
        WriteCalls = 0
        ViewCalls = 0
        LastOutput = struct()
    end
    properties
        Bytes = NaN
        CorruptObservation = false
    end
    methods
        function obj=ProgressMonitorProbe(settings,varargin)
            obj@mdemat.utils.analyze.ProgressMonitor(settings,varargin{:});
            obj.Bytes=321;
        end
    end
    methods (Access = protected)
        function sample=sampleMemory(obj)
            assert(isfinite(obj.Bytes),'mdemat:test:PrematureObserverStage', ...
                'A parent constructor called a stage before child initialization.');
            obj.SampleCalls=obj.SampleCalls+1;
            sample=struct('Available',true,'Bytes',obj.Bytes,'Reason','probe');
        end
        function writeProgress(obj,value)
            obj.WriteCalls=obj.WriteCalls+1;obj.LastOutput=value;
        end
        function report=decorateReport(obj,report)
            obj.ViewCalls=obj.ViewCalls+1;report.ProbeClass=class(obj);
            if obj.CorruptObservation,report.AcceptedStep=999;end
        end
    end
end
