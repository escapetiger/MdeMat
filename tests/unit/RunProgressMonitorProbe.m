classdef RunProgressMonitorProbe < mdemat.custom.execution.RunProgressMonitor
    properties (SetAccess = private)
        SampleCalls = 0
    end
    methods
        function obj=RunProgressMonitorProbe(settings,varargin)
            obj@mdemat.custom.execution.RunProgressMonitor(settings,varargin{:});
        end
    end
    methods (Access = protected)
        function sample=sampleMemory(obj)
            obj.SampleCalls=obj.SampleCalls+1;
            sample=struct('Available',true,'Bytes',456,'Reason','run probe');
        end
        function report=decorateReport(obj,report)
            report=decorateReport@mdemat.custom.execution.RunProgressMonitor(obj,report);
            report.Specialization=class(obj);
        end
    end
end
