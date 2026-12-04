classdef DirkIntegrator < mdemat.common.ode.OdeIntegrator
    %DIRKINTEGRATOR Diagonally implicit stages; residual and solves are open.
    methods
        function obj=DirkIntegrator(definition)
            definition=mdemat.common.ode.validateMethodData(definition,"dirk");
            obj@mdemat.common.ode.OdeIntegrator(definition);
        end
    end
    methods (Access=protected)
        function [candidate,work,info]=step(obj,problem,accepted,t,h,work)
            [u,work]=obj.prepareStep(accepted,t,h,work);d=obj.Definition;
            slopes=cell(1,numel(d.c));cache=work.Cache;reports={};last=[];
            for i=1:numel(d.c)
                [last,slopes{i},cache,report]=obj.stage(i,problem,u,t,h,slopes,cache,size(accepted));
                if ~isempty(fieldnames(report)),reports{end+1}=report;end
            end
            if d.c(end)==1&&isequal(d.b,d.A(end,:)),result=last;
            else,result=obj.finishStep(u,h,slopes);end
            [candidate,work,info]=obj.completeStep(result,accepted,t,work,cache,reports);
        end
        function [Y,k,cache,report]=stage(obj,i,problem,u,t,h,slopes,cache,shape)
            base=obj.stageState(i,u,h,slopes);ti=t+h*obj.Definition.c(i);
            [M,cache]=obj.setLhs(problem,ti,size(u,1),u,cache);a=h*obj.Definition.A(i,i);
            if a==0,Y=base;report=struct();
            else
                [Y,cache,report]=obj.solveImplicitStage(problem,ti,a,M*base,u,shape,cache,2*i,"all",M);
                report=obj.verifyImplicitStage(problem,ti,a,M*base,u,Y,shape,"all",M,report);
            end
            f=obj.setRhs(problem,ti,Y,shape);
            [k,cache]=obj.solveLinearStage(M,f,cache,2*numel(obj.Definition.c)+4);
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
