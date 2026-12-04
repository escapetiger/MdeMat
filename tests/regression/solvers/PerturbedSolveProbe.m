classdef PerturbedSolveProbe < handle
    %PERTURBEDSOLVEPROBE Deliberately inaccurate finite solve for acceptance tests.
    properties (Constant)
        AbsoluteTolerance = 0
        KrylovOpts = struct('tol',1e-8)
    end
    methods
        function [solution,statistics] = solve(obj,options)
            arguments
                obj
                options.A
                options.b
            end
            solution = options.A\options.b;
            solution(1) = 1.01*solution(1);
            statistics = struct('converged',true,'relativeResidual',0);
        end
    end
end
