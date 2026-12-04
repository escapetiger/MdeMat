classdef FormContractionProbe < mdemat.common.fem.MassForm
    %FORMCONTRACTIONPROBE Expose the real shared integration stage to oracles.
    methods
        function obj=FormContractionProbe(varargin)
            obj@mdemat.common.fem.MassForm(varargin{:});
        end
        function A=contract(obj,T,U,C,weights,determinant)
            A=obj.integratePair(T,U,C,struct('Determinant',determinant),weights);
        end
        function [T,U]=tables(obj,xi,cellId,order)
            [T,U]=obj.tabulatePair(xi,cellId,order);
        end
    end
end
