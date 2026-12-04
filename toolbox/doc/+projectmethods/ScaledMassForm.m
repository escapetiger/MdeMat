classdef ScaledMassForm < mdemat.common.fem.MassForm
    %SCALEDMASSFORM a(v,u)=2*integral(conj(v)*u), using the actual cell stage.
    methods
        function obj=ScaledMassForm(varargin)
            obj@mdemat.common.fem.MassForm(varargin{:});
        end
    end
    methods (Access=protected)
        function matrix=localMatrix(obj,geometry,points,weights,cellId)
            matrix=2*localMatrix@mdemat.common.fem.MassForm(obj,geometry,points,weights,cellId);
        end
        function parameters=formParameters(~),parameters=struct('Scale',2);end
    end
end
