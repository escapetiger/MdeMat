classdef ScaledFiniteDifferenceReactionProbe < mdemat.application.elliptic.FiniteDifferenceReactionDiffusionSolver
    methods
        function obj=ScaledFiniteDifferenceReactionProbe(grid)
            obj@mdemat.application.elliptic.FiniteDifferenceReactionDiffusionSolver(grid);
        end
    end
    methods (Access=protected)
        function value=reactionValue(~,reaction,field),value=2*reaction(field);end
        function value=reactionJacobian(~,derivative,field),value=2*derivative(field);end
    end
end
