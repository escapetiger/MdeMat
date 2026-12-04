classdef CountingPolynomialBasis < mdemat.data.function.Function
    %COUNTINGPOLYNOMIALBASIS Independent basis-evaluation count fixture.
    properties
        Evaluations = 0
    end
    methods
        function obj=CountingPolynomialBasis()
            obj@mdemat.data.function.Function(nDims=1,nCodims=2);
        end
    end
    methods (Access=protected)
        function values=evalImpl(obj,points)
            obj.Evaluations=obj.Evaluations+1;
            values=[ones(1,size(points,2));points];
        end
        function values=diffImpl(~,points,order)
            values=zeros(2,size(points,2));
            if order==1, values(2,:)=1; end
        end
    end
end
