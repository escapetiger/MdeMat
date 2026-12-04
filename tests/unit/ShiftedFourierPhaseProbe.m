classdef ShiftedFourierPhaseProbe < mdemat.data.function.FourierBasis
    %SHIFTEDFOURIERPHASEPROBE f_k(x)=cos/sin(k*(2*pi*x/L+pi*Shift)).
    properties (SetAccess = private)
        Shift = NaN
        CoordinateCalls = 0
    end
    methods
        function obj=ShiftedFourierPhaseProbe(degree,shift,varargin)
            obj@mdemat.data.function.FourierBasis(degree,varargin{:});
            obj.Shift=shift;
        end
    end
    methods (Access = protected)
        function [halfTurns,logLength]=coordinateHalfTurns(obj,points)
            assert(isfinite(obj.Shift),'mdemat:test:PrematureFourierPhase', ...
                'The parent constructor read a child phase before initialization.');
            obj.CoordinateCalls=obj.CoordinateCalls+1;
            [halfTurns,logLength]=coordinateHalfTurns@mdemat.data.function.FourierBasis(obj,points);
            halfTurns=halfTurns+obj.Shift;
        end
    end
end
