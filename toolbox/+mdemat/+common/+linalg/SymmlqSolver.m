classdef SymmlqSolver < mdemat.common.linalg.KrylovSolver
    %SYMMLQSOLVER Concrete native SYMMLQ identity and preparation boundary.
    % Override preparePreconditioner/solveSystem to specialize the method.
    % Its native internal iteration is deliberately not advertised as virtual.
    methods
        function obj=SymmlqSolver(varargin),obj@mdemat.common.linalg.KrylovSolver("symmlq",varargin{:});end
    end
    methods (Access=protected)
        function candidate=createCopy(obj),candidate=mdemat.common.linalg.SymmlqSolver(obj.settings());end
        function [x,flag,rel,iter,resvec]=invokeNative(~,varargin)
            [x,flag,rel,iter,resvec]=symmlq(varargin{:});
        end
    end
end
