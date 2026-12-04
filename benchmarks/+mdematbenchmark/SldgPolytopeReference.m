classdef SldgPolytopeReference < mdemat.custom.sldg.SemiLagrangianAssembly
    %SLDGPOLYTOPEREFERENCE Retained geometric oracle for Cartesian benchmarks.
    methods
        function obj=SldgPolytopeReference(space,boundary)
            obj@mdemat.custom.sldg.SemiLagrangianAssembly(space,boundary);
        end
    end
    methods (Access=protected)
        function value=assembleGridMatrix(obj,varargin)
            value=obj.assemblePolytopeMatrix(varargin{:});
        end
    end
end
