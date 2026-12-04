classdef ScaledGeneralizedLaplacianProbe < mdemat.common.fdm.GeneralizedLaplacianOperator
    properties
        Scale = 2
    end
    methods
        function obj=ScaledGeneralizedLaplacianProbe(varargin)
            obj@mdemat.common.fdm.GeneralizedLaplacianOperator(varargin{:});
        end
    end
    methods (Access=protected)
        function value=algorithmParameters(obj),value=struct('Scale',obj.Scale);end
        function value=assembleLaplacian(obj,plan)
            value=obj.Scale*assembleLaplacian@mdemat.common.fdm.GeneralizedLaplacianOperator(obj,plan);
        end
        function value=applyLaplacian(obj,plan,field,operation)
            if operation=="normal"
                value=obj.Scale*applyLaplacian@mdemat.common.fdm.GeneralizedLaplacianOperator(obj,plan,field,operation);
            else
                matrix=obj.assembleLaplacian(plan);value=matrix'*field;
            end
        end
    end
end
