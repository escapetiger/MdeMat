classdef FormContraction < mdemat.common.fem.MassForm
    %FORMCONTRACTION Measure the actual protected contraction stage in situ.
    methods
        function obj=FormContraction(varargin)
            obj@mdemat.common.fem.MassForm(varargin{:});
        end
        function A=contract(obj,T,U,C,weights)
            A=obj.integratePair(T,U,C,struct('Determinant',.37),weights);
        end
    end
end
