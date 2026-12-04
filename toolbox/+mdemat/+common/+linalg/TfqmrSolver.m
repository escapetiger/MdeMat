classdef TfqmrSolver < mdemat.common.linalg.KrylovSolver
    %TFQMRSOLVER Concrete native TFQMR identity and preparation boundary.
    % Override preparePreconditioner/solveSystem to specialize the method.
    % Its native internal iteration is deliberately not advertised as virtual.
    methods
        function obj=TfqmrSolver(varargin),obj@mdemat.common.linalg.KrylovSolver("tfqmr",varargin{:});end
    end
    methods (Access=protected)
        function candidate=createCopy(obj),candidate=mdemat.common.linalg.TfqmrSolver(obj.settings());end
        function [x,flag,rel,iter,resvec]=invokeNative(~,varargin)
            [x,flag,rel,iter,resvec]=tfqmr(varargin{:});
        end
    end
end
