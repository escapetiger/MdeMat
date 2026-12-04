classdef CountingMonitor < mdemat.utils.analyze.ProgressMonitor
    %COUNTINGMONITOR Observe actual memory sampling without changing numerics.
    properties (SetAccess=private)
        Samples = 0
    end
    methods
        function obj=CountingMonitor()
            obj@mdemat.utils.analyze.ProgressMonitor(struct('Level',0,'MemoryEnabled',true));
        end
    end
    methods (Access=protected)
        function memory=sampleMemory(obj)
            obj.Samples=obj.Samples+1;
            memory=sampleMemory@mdemat.utils.analyze.ProgressMonitor(obj);
        end
    end
end
