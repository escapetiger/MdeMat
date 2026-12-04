classdef ExactDecayBeProbe < mdemat.common.ode.BeIntegrator
    properties (SetAccess=private)
        Rate
        Calls = 0
    end
    methods
        function obj=ExactDecayBeProbe(rate)
            obj@mdemat.common.ode.BeIntegrator();obj.Rate=rate;obj.Definition.Order=NaN;
        end
    end
    methods (Access=protected)
        function [candidate,work,info]=step(obj,p,accepted,t,h,work)
            if ~isfield(p,'Linear')||~isequal(p.Linear,-obj.Rate)
                error('mdemat:test:DecayModel','This exact flow is defined for its declared scalar rate.');
            end
            obj.Calls=obj.Calls+1;[u,work]=obj.prepareStep(accepted,t,h,work);
            [candidate,work,info]=obj.completeStep(exp(-obj.Rate*h)*u,accepted,t,work,{},{});
        end
        function value=algorithmParameters(obj),value=struct('Rate',obj.Rate);end
    end
end
