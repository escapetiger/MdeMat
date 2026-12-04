classdef ApHermiteForceProbe < mdemat.application.plasma.ApDghsScheme
    %APHERMITEFORCEPROBE Expose the equilibrium electric substep.
    methods
        function obj = ApHermiteForceProbe(options)
            arguments
                options.config (1,1) struct = struct()
            end
            obj@mdemat.application.plasma.ApDghsScheme(config=options.config);
            obj.completeConstruction('ApHermiteForceProbe');
        end
        function [constant, meanWeights] = gaugeWeights(obj, state)
            [constant, meanWeights] = obj.poissonGauge(state);
        end

        function state = forceStep(obj, state, dt, method)
            if ~isobject(method)
                if strcmp(method,'midpoint'),method='imp';end
                method=mdemat.common.dae.structured.createIntegrator(method,1);
            end
            state=obj.stepFrozenForce(state,dt,method);
        end
    end
end
