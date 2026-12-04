classdef PcgSolver < mdemat.common.linalg.KrylovSolver
    %PCGSOLVER Concrete native PCG identity and preparation boundary.
    % Override preparePreconditioner/solveSystem to specialize the method.
    % Its native internal iteration is deliberately not advertised as virtual.
    methods
        function obj=PcgSolver(varargin),obj@mdemat.common.linalg.KrylovSolver("pcg",varargin{:});end
    end
    methods (Access=protected)
        function candidate=createCopy(obj),candidate=mdemat.common.linalg.PcgSolver(obj.settings());end
        function [x,flag,rel,iter,resvec]=invokeNative(~,varargin)
            [x,flag,rel,iter,resvec]=pcg(varargin{:});
        end
    end
end
