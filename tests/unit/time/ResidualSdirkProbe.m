classdef ResidualSdirkProbe < mdemat.common.dae.Sdirk2Integrator
    properties (SetAccess=private)
        Calls = 0
        Bad = false
    end
    methods
        function obj=ResidualSdirkProbe(bad)
            if nargin<1,bad=false;end
            obj@mdemat.common.dae.Sdirk2Integrator();obj.Bad=bad;
        end
    end
    methods (Access=protected)
        function [Y,report]=solveStage(obj,~,~,a,base,~,~)
            obj.Calls=obj.Calls+1;Y=base/(1+a);report=struct();
            if obj.Bad,Y=0*base;end
        end
        function value=algorithmParameters(obj),value=struct('Bad',obj.Bad);end
    end
end
