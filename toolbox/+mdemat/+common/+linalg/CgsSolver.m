classdef CgsSolver < mdemat.common.linalg.KrylovSolver
    %CGSSOLVER Concrete native CGS identity and preparation boundary.
    % Override preparePreconditioner/solveSystem to specialize the method.
    % Its native internal iteration is deliberately not advertised as virtual.
    methods
        function obj=CgsSolver(varargin),obj@mdemat.common.linalg.KrylovSolver("cgs",varargin{:});end
    end
    methods (Access=protected)
        function candidate=createCopy(obj),candidate=mdemat.common.linalg.CgsSolver(obj.settings());end
        function [x,flag,rel,iter,resvec]=invokeNative(~,varargin)
            [x,flag,rel,iter,resvec]=cgs(varargin{:});
        end
    end
end
