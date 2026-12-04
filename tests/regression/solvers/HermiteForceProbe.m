classdef HermiteForceProbe < mdemat.application.plasma.DghsScheme
    %HERMITFORCEPROBE Expose the protected electric substep for regression.
    methods
        function obj = HermiteForceProbe(options)
            arguments
                options.config (1,1) struct = struct()
            end
            obj@mdemat.application.plasma.DghsScheme(config=options.config);
            obj.completeConstruction('HermiteForceProbe');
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
