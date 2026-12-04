classdef AlgebraGmresProbe < mdemat.common.linalg.GmresSolver
    properties (SetAccess=private)
        Preparations=0
    end
    methods
        function obj=AlgebraGmresProbe(varargin),obj@mdemat.common.linalg.GmresSolver(varargin{:});end
    end
    methods (Access=protected)
        function cache=prepareOperator(obj,A)
            obj.Preparations=obj.Preparations+1;
            cache=prepareOperator@mdemat.common.linalg.GmresSolver(obj,A);
        end
        function candidate=createCopy(obj),candidate=AlgebraGmresProbe(obj.settings());end
    end
end
