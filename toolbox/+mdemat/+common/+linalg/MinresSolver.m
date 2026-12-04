classdef MinresSolver < mdemat.common.linalg.KrylovSolver
    %MINRESSOLVER Concrete native MINRES identity and preparation boundary.
    % Override preparePreconditioner/solveSystem to specialize the method.
    % Its native internal iteration is deliberately not advertised as virtual.
    methods
        function obj=MinresSolver(varargin),obj@mdemat.common.linalg.KrylovSolver("minres",varargin{:});end
    end
    methods (Access=protected)
        function candidate=createCopy(obj),candidate=mdemat.common.linalg.MinresSolver(obj.settings());end
        function [x,flag,rel,iter,resvec]=invokeNative(~,varargin)
            [x,flag,rel,iter,resvec]=minres(varargin{:});
        end
    end
end
