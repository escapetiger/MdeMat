classdef CartesianTransferProbe < mdemat.custom.sldg.SemiLagrangianAssembly
    %CARTESIANTRANSFERPROBE Observe/replace the real Cartesian overlap stage.
    properties
        MatrixCalls=0
        UsePolytope=false
        RejectNext=false
    end
    methods
        function obj=CartesianTransferProbe(space,boundary)
            obj@mdemat.custom.sldg.SemiLagrangianAssembly(space,boundary);
        end
    end
    methods (Access=protected)
        function value=assembleGridMatrix(obj,varargin)
            obj.MatrixCalls=obj.MatrixCalls+1;
            if obj.UsePolytope
                value=obj.assemblePolytopeMatrix(varargin{:});
            else
                value=assembleGridMatrix@mdemat.custom.sldg.SemiLagrangianAssembly(obj,varargin{:});
            end
            if obj.RejectNext,obj.RejectNext=false;value(1)=NaN;end
        end
    end
end
