classdef PdgPoissonSolver < mdemat.application.elliptic.PoissonSolver
    %PDGPOISSONSOLVER Primal DG Poisson after eliminating q=grad(u).
    methods
        function obj=PdgPoissonSolver(space,varargin)
            obj@mdemat.application.elliptic.PoissonSolver(space,"pdg",varargin{:});
        end
    end
    methods (Access=protected)
        function [matrix,constraint,nullVector]=assembleSystem(obj,dual,weights,constant)
            matrix=sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs);
            for d=1:obj.Space.NDims
                matrix=matrix-dual{1,1}{d}-dual{1,2}{d}*dual{2,1}{d};
            end
            constraint=weights;nullVector=constant;
        end
        function rhs=assembleLoad(obj,force,primary,gradientTrace,dual)
            rhs=force+primary;
            for d=1:obj.Space.NDims,rhs=rhs+dual{1,2}{d}*gradientTrace(:,d);end
        end
        function [potential,gradient]=recoverFields(obj,packed,gradientTrace,dual)
            potential=packed;gradient=zeros(obj.Space.NGlobalDofs,obj.Space.NDims,'like',packed);
            for d=1:obj.Space.NDims,gradient(:,d)=dual{2,1}{d}*potential+gradientTrace(:,d);end
        end
    end
end
