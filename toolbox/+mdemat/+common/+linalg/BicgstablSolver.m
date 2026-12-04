classdef BicgstablSolver < mdemat.common.linalg.KrylovSolver
    %BICGSTABLSOLVER Concrete native BICGSTABL identity and preparation boundary.
    % Override preparePreconditioner/solveSystem to specialize the method.
    % Its native internal iteration is deliberately not advertised as virtual.
    methods
        function obj=BicgstablSolver(varargin),obj@mdemat.common.linalg.KrylovSolver("bicgstabl",varargin{:});end
    end
    methods (Access=protected)
        function candidate=createCopy(obj),candidate=mdemat.common.linalg.BicgstablSolver(obj.settings());end
        function [x,flag,rel,iter,resvec]=invokeNative(~,varargin)
            [x,flag,rel,iter,resvec]=bicgstabl(varargin{:});
        end
    end
end
