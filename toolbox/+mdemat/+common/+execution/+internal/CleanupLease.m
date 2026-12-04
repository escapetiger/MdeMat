classdef CleanupLease < handle
    %CLEANUPLEASE Owner-local, nonpersistent resource lifetime implementation.
    % Never share this lease with user code or save it in a numeric record.
    % onCleanup captures this handle by value, independently of a run frame.
    properties (Access=private)
        Operation
        Work
        Done = false
    end
    methods
        function obj=CleanupLease(operation,work)
            obj.Operation=operation;obj.Work=work;
        end
        function update(obj,work)
            if obj.Done,error('mdemat:execution:ReleasedWork','Cannot replace released work.');end
            obj.Work=work;
        end
        function close(obj)
            if obj.Done,return;end
            obj.Done=true;
            operation=obj.Operation;work=obj.Work;
            obj.Work=[];obj.Operation=[];
            operation(work);
        end
    end
end
