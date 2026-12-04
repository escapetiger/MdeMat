classdef ReactionStiffnessProbe < mdemat.common.fem.StiffnessForm
    %REACTIONSTIFFNESSPROBE Specialize a real stage, including default r=0.
    properties (SetAccess=private)
        ReactionCalls = 0
    end
    methods
        function obj=ReactionStiffnessProbe(space)
            obj@mdemat.common.fem.StiffnessForm(space);
        end
    end
    methods (Access=protected)
        function R=reactionValues(obj,geometry,xi,cellId)
            obj.ReactionCalls=obj.ReactionCalls+1;
            R=reactionValues@mdemat.common.fem.StiffnessForm(obj,geometry,xi,cellId)+1;
        end
    end
end
