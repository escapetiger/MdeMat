classdef HermiteForceStageSolver
    %HERMITEFORCESTAGESOLVER Exact unit-mass lower-Hermite stage recurrence.
    % Y_k=base_k+a*T*(Y_(k-1)-equilibrium_(k-1))*rate_(k-1).
    % It solves the declared stage equation; the time method independently
    % verifies the original scaled residual before accepting the stage.
    properties (SetAccess=private)
        Matrix
        Rates
        Equilibrium
        Shape
    end
    methods
        function obj=HermiteForceStageSolver(matrix,rates,equilibrium)
            if ~ismatrix(matrix)||size(matrix,1)~=size(matrix,2)||~allfinite(matrix)|| ...
                    size(equilibrium,1)~=size(matrix,1)||numel(rates)~=size(equilibrium,2)-1|| ...
                    ~allfinite(equilibrium)||~allfinite(rates)
                error('mdemat:plasma:ForceStageShape','Hermite stage axes and values must agree.');
            end
            obj.Matrix=matrix;obj.Rates=reshape(rates,1,[]);obj.Equilibrium=equilibrium;obj.Shape=size(equilibrium);
        end
        function [value,report]=solve(obj,residual,guess,equation)
            n=prod(obj.Shape);
            if ~isequal(equation.Mass,speye(n))||numel(equation.Base)~=n||numel(guess)~=n
                error('mdemat:plasma:ForceStageMass','The closed Hermite recurrence requires its declared unit mass.');
            end
            base=reshape(equation.Base,obj.Shape);
            value=solveHermiteStage(obj.Matrix,obj.Rates,obj.Equilibrium,equation.Factor,base);
            value=value(:);r=residual(value);
            report=struct('nlIter',0,'fNorm',norm(r),'xNorm',norm(value-guess), ...
                'convergedId',1,'convergedMessage','Exact lower-Hermite stage recurrence', ...
                'Method','HermiteForwardSubstitution','krylovStats',struct());
        end
    end
end
