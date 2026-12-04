classdef BicgstabSolver < mdemat.common.linalg.KrylovSolver
    %BICGSTABSOLVER Concrete native BICGSTAB identity and preparation boundary.
    % Override preparePreconditioner/solveSystem to specialize the method.
    % Its native internal iteration is deliberately not advertised as virtual.
    methods
        function obj=BicgstabSolver(varargin),obj@mdemat.common.linalg.KrylovSolver("bicgstab",varargin{:});end
    end
    methods (Access=protected)
        function candidate=createCopy(obj),candidate=mdemat.common.linalg.BicgstabSolver(obj.settings());end
        function [x,flag,rel,iter,resvec]=invokeNative(~,varargin)
            [x,flag,rel,iter,resvec]=bicgstab(varargin{:});
        end
    end
end
