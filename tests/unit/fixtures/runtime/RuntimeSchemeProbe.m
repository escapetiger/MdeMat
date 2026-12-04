classdef RuntimeSchemeProbe < mdemat.application.hyperbolic.UwdgScheme
    % Controlled ODE lifecycle: U'=-U with an optional accepted-step failure.
    properties
        FailAtStep = Inf
    end
    methods
        function obj = RuntimeSchemeProbe(config)
            obj@mdemat.application.hyperbolic.UwdgScheme(config=config);
            obj.completeConstruction('RuntimeSchemeProbe');
        end
        function state = prepare(obj,state)
            % Resume rebuilds only the known numerical operator; no fresh DOFs.
            obj.L = -speye(state.XDisc.NGlobalDofs);
        end
        function state = initialize(obj, state)
            state.setDof('U', ones(state.XDisc.NGlobalDofs, 1));
            obj.L = -speye(state.XDisc.NGlobalDofs);
        end
        function state = step(obj, state)
            if obj.TDisc.Time.Count-1 >= obj.FailAtStep
                error('mdemat:test:InjectedStepFailure', 'Deliberate numerical-step failure.');
            end
            state = step@mdemat.application.hyperbolic.UwdgScheme(obj, state);
        end
        function state = finalize(obj, state) %#ok<INUSD>
        end
    end
end
