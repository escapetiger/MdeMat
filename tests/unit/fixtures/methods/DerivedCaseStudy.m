classdef DerivedCaseStudy < mdemat.common.execution.Study
    properties (SetAccess=private)
        Calls = [0,0,0]
    end
    methods
        function obj=DerivedCaseStudy(cases)
            obj@mdemat.common.execution.Study(cases);
        end
    end
    methods (Access=protected)
        function [value,inner]=solveCase(obj,item,index)
            obj.Calls(1)=obj.Calls(1)+1;value=item^2;inner=struct('Index',index);
        end
        function observation=assessCase(obj,item,value,~,~)
            obj.Calls(2)=obj.Calls(2)+1;observation=struct('Error',abs(value-item^2),'Value',value);
        end
        function value=summarize(obj,observations)
            obj.Calls(3)=obj.Calls(3)+1;
            value=sum(cellfun(@(x)x.Value,observations));
        end
    end
end
