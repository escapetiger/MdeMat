classdef CountingBasis < mdemat.data.function.Function
    %COUNTINGBASIS Untimed benchmark instrumentation, never production state.
    % The timed workload uses the original basis without this decorator.
    properties (SetAccess = private)
        Delegate
        EvaluationCalls = 0
        EvaluatedPoints = 0
    end
    methods
        function obj=CountingBasis(delegate)
            obj@mdemat.data.function.Function(nDims=delegate.NDims,nCodims=delegate.NCodims);
            obj.Delegate=delegate;
        end
    end
    methods (Access = protected)
        function value=evalImpl(obj,points)
            obj.EvaluationCalls=obj.EvaluationCalls+1;
            obj.EvaluatedPoints=obj.EvaluatedPoints+size(points,2);
            value=obj.Delegate.eval(points);
        end
    end
end
