classdef DenseSecondSdirkProbe < mdemat.common.ode.Sdirk2Integrator
    properties (SetAccess=private)
        LinearCalls = 0
        NonlinearCalls = 0
        Bad = false
    end
    methods
        function obj=DenseSecondSdirkProbe(bad)
            if nargin<1,bad=false;end
            obj@mdemat.common.ode.Sdirk2Integrator();obj.Bad=bad;
        end
    end
    methods (Access=protected)
        function [u,cache]=solveLinearStage(obj,A,b,cache,index)
            if index==4,obj.LinearCalls=obj.LinearCalls+1;u=full(A)\b;
            else,[u,cache]=solveLinearStage@mdemat.common.ode.OdeIntegrator(obj,A,b,cache,index);end
        end
        function [Y,cache,report]=solveImplicitStage(obj,p,t,a,base,guess,shape,cache,index,part,M)
            if index==4&&isfield(p,'Rhs')
                obj.NonlinearCalls=obj.NonlinearCalls+1;report=struct();
                if obj.Bad,Y=guess;else,Y=2*base./(1+sqrt(1+4*a*base));end
            else
                [Y,cache,report]=solveImplicitStage@mdemat.common.ode.OdeIntegrator(obj,p,t,a,base,guess,shape,cache,index,part,M);
            end
        end
        function value=algorithmParameters(obj),value=struct('Bad',obj.Bad);end
    end
end
