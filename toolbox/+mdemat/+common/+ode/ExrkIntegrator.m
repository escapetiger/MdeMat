classdef ExrkIntegrator < mdemat.common.ode.OdeIntegrator
    %EXRKINTEGRATOR Explicit Runge--Kutta with overridable mathematical stages.
    methods
        function obj=ExrkIntegrator(definition)
            if nargin<1,error('mdemat:ode:InvalidTableau','Supply a validated explicit tableau.');end
            definition=mdemat.common.ode.validateMethodData(definition,"erk");
            obj@mdemat.common.ode.OdeIntegrator(definition);
        end
    end
    methods (Access=protected)
        function [candidate,work,info]=step(obj,problem,accepted,t,h,work)
            [u,work]=obj.prepareStep(accepted,t,h,work);d=obj.Definition;
            slopes=cell(1,numel(d.c));cache=work.Cache;reports={};
            for i=1:numel(d.c)
                [~,slopes{i},cache,report]=obj.stage(i,problem,u,t,h,slopes,cache,size(accepted));
                if ~isempty(fieldnames(report)),reports{end+1}=report;end
            end
            result=obj.finishStep(u,h,slopes);
            [candidate,work,info]=obj.completeStep(result,accepted,t,work,cache,reports);
        end
        function [Y,k,cache,report]=stage(obj,i,problem,u,t,h,slopes,cache,shape)
            Y=obj.stageState(i,u,h,slopes);ti=t+h*obj.Definition.c(i);
            [M,cache]=obj.setLhs(problem,ti,size(u,1),u,cache);
            f=obj.setRhs(problem,ti,Y,shape);
            [k,cache]=obj.solveLinearStage(M,f,cache,2*numel(obj.Definition.c)+4);report=struct();
        end
        function Y=stageState(obj,i,u,h,slopes)
            Y=u;for j=1:i-1,Y=Y+h*obj.Definition.A(i,j)*slopes{j};end
        end
        function [M,cache]=setLhs(obj,problem,t,count,prototype,cache)
            [M,cache]=obj.mass(problem,t,count,prototype,cache);
        end
        function f=setRhs(obj,problem,t,Y,shape)
            f=obj.rhs(problem,t,Y,shape,"all");
        end
        function result=finishStep(obj,u,h,slopes)
            result=u;for j=1:numel(slopes),result=result+h*obj.Definition.b(j)*slopes{j};end
        end
    end
end
