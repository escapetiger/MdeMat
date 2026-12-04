classdef StrangIntegrator < mdemat.common.splitting.SeparableIntegrator
    %StrangIntegrator Ordered flow composition with actual overridable substeps.
    % Nominal order 2 requires sufficiently accurate compatible subflows;
    % restarting a multistep history does not define such a flow.
    properties (Constant)
        Order = 2
    end
    methods
        function obj=StrangIntegrator(options)
            arguments
                options.factors = {}
            end
            obj@mdemat.common.splitting.SeparableIntegrator(factors=options.factors);
        end
    end
    methods (Access=protected)
        function [indices,starts,steps]=substeps(obj,time,stepSize)
            n=obj.NFactors;
            if n==1,indices=1;starts=time;steps=stepSize;return;end
            middle=time+stepSize/2;last=time+stepSize;
            forward=middle-time;backward=last-middle;
            if middle<=time||middle>=last
                middle=time;forward=stepSize/2;backward=stepSize/2;
            end
            indices=[1:n-1,n,n-1:-1:1];
            starts=[repmat(time,1,n),repmat(middle,1,n-1)];
            steps=[repmat(forward,1,n-1),stepSize,repmat(backward,1,n-1)];
        end
    end
end
