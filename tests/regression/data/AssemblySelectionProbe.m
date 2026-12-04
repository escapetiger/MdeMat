classdef AssemblySelectionProbe
    %ASSEMBLYSELECTIONPROBE Test fixture for public sparse scatter functions.
    properties
        Space
    end
    methods
        function obj=AssemblySelectionProbe(space), obj.Space=space; end
        function result=matrix(obj,local,varargin)
            result=mdemat.common.fem.scatterMatrix(obj.Space,obj.Space,mdemat.common.fem.localMatrixBlock(obj.Space,obj.Space,local,varargin{:}));
        end
        function result=vector(obj,local,varargin)
            result=mdemat.common.fem.scatterVector(obj.Space,mdemat.common.fem.localLoadBlock(obj.Space,local,varargin{:}));
        end
    end
end
