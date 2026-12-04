classdef LieTrotterIntegrator < mdemat.common.splitting.SeparableIntegrator
    %LieTrotterIntegrator Ordered flow composition with actual overridable substeps.
    % Nominal order 1 requires sufficiently accurate compatible subflows;
    % restarting a multistep history does not define such a flow.
    properties (Constant)
        Order = 1
    end
    methods
        function obj=LieTrotterIntegrator(options)
            arguments
                options.factors = {}
            end
            obj@mdemat.common.splitting.SeparableIntegrator(factors=options.factors);
        end
    end
    methods (Access=protected)
        function [indices,starts,steps]=substeps(obj,time,stepSize)
            indices=1:obj.NFactors;
            starts=repmat(time,1,obj.NFactors);steps=repmat(stepSize,1,obj.NFactors);
        end
    end
end
