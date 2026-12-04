classdef PolytopeTransferProbe < mdemat.custom.sldg.SemiLagrangianAssembly
    properties
        MatrixCalls=0
        RejectNext=false
    end
    methods
        function obj=PolytopeTransferProbe(space,boundary)
            obj@mdemat.custom.sldg.SemiLagrangianAssembly(space,boundary);
        end
    end
    methods (Access=protected)
        function value=assemblePolytopeMatrix(obj,varargin)
            obj.MatrixCalls=obj.MatrixCalls+1;
            value=assemblePolytopeMatrix@mdemat.custom.sldg.SemiLagrangianAssembly(obj,varargin{:});
            if obj.RejectNext,obj.RejectNext=false;value(1)=NaN;end
        end
    end
end
