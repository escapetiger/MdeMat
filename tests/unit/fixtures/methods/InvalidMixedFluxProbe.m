classdef InvalidMixedFluxProbe < mdemat.application.elliptic.MixedPoissonSolver
    methods
        function obj=InvalidMixedFluxProbe(varargin)
            obj@mdemat.application.elliptic.MixedPoissonSolver(varargin{:});
        end
    end
    methods (Access=protected)
        function [value,report]=solveSystem(obj,varargin)
            [value,report]=solveSystem@mdemat.application.elliptic.MixedPoissonSolver(obj,varargin{:});
            value(1,:)=NaN;
        end
    end
end
