classdef LdgPoissonSolver < mdemat.application.elliptic.PoissonSolver
    %LDGPOISSONSOLVER Mixed LDG equations for u and q=grad(u).
    %   The protected system/load/reconstruction phases are the operations
    %   called by the shared accepted-result and cache lifecycle.
    methods
        function obj=LdgPoissonSolver(space,varargin)
            obj@mdemat.application.elliptic.PoissonSolver(space,"ldg",varargin{:});
        end
    end
    methods (Access=protected)
        function [matrix,constraint,nullVector]=assembleSystem(obj,dual,weights,constant)
            ng=obj.Space.NGlobalDofs;nd=obj.Space.NDims;
            blocks=repmat({sparse(ng,ng)},nd+1,nd+1);
            for d=1:nd
                blocks{1,1}=blocks{1,1}-dual{1,1}{d};
                blocks{1,d+1}=-dual{1,2}{d};
                blocks{d+1,1}=-dual{2,1}{d};
                blocks{d+1,d+1}=speye(ng);
            end
            matrix=mdemat.common.linalg.block(blocks);
            constraint=[weights;zeros(nd*ng,1)];
            nullVector=[constant;zeros(nd*ng,1)];
        end
        function rhs=assembleLoad(~,force,primary,gradientTrace,~)
            rhs=[force+primary;gradientTrace(:)];
        end
        function [potential,gradient]=recoverFields(obj,packed,~,~)
            values=reshape(packed,obj.Space.NGlobalDofs,obj.Space.NDims+1);
            potential=values(:,1);gradient=values(:,2:end);
        end
    end
end
