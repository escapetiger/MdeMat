classdef SpecularTransferProbe < mdemat.custom.sldg.SemiLagrangianAssembly
    properties
        Calls=0
        RejectNext=false
        ReenterNext=false
    end
    methods
        function obj=SpecularTransferProbe(space)
            obj@mdemat.custom.sldg.SemiLagrangianAssembly(space,'reflecting');
        end
    end
    methods (Access=protected)
        function value=assembleReflectingMatrix(obj,varargin)
            obj.Calls=obj.Calls+1;
            if obj.ReenterNext,obj.ReenterNext=false;obj.reset();end
            value=assembleReflectingMatrix@mdemat.custom.sldg.SemiLagrangianAssembly(obj,varargin{:});
            if obj.RejectNext,obj.RejectNext=false;value(1)=Inf;end
        end
    end
end
