classdef GmresSolver < mdemat.common.linalg.KrylovSolver
    %GMRESSOLVER Concrete native GMRES identity and preparation boundary.
    % Override preparePreconditioner/solveSystem to specialize the method.
    % Its native internal iteration is deliberately not advertised as virtual.
    methods
        function obj=GmresSolver(varargin),obj@mdemat.common.linalg.KrylovSolver("gmres",varargin{:});end
    end
    methods (Access=protected)
        function candidate=createCopy(obj),candidate=mdemat.common.linalg.GmresSolver(obj.settings());end
        function [x,flag,rel,iter,resvec]=invokeNative(~,varargin)
            [x,flag,rel,iter,resvec]=gmres(varargin{:});
        end
    end
end
