classdef ImexrkIntegrator < mdemat.common.ode.OdeIntegrator
    %IMEXRKINTEGRATOR Additive RK, with actual initial and later stage methods.
    methods
        function obj=ImexrkIntegrator(definition)
            definition=mdemat.common.ode.validateMethodData(definition,"imex");
            obj@mdemat.common.ode.OdeIntegrator(definition);
        end
    end
    methods (Access=protected)
        function [candidate,work,info]=step(obj,problem,accepted,t,h,work)
            [u,work]=obj.prepareStep(accepted,t,h,work);d=obj.Definition;s=numel(d.c);
            ki=cell(1,s-1);ke=cell(1,s);cache=work.Cache;reports={};shape=size(accepted);
            [ke{1},cache]=obj.initialExplicitStage(problem,u,t,shape,cache);
            for i=1:s-1
                [~,ki{i},ke{i+1},cache,report]=obj.stage(i,problem,u,t,h,ki,ke,shape,cache);
                reports{end+1}=report;
            end
            result=obj.finishStep(u,h,ki,ke);
            [candidate,work,info]=obj.completeStep(result,accepted,t,work,cache,reports);
        end
        function [k,cache]=initialExplicitStage(obj,p,u,t,shape,cache)
            [M,cache]=obj.mass(p,t,size(u,1),u,cache);f=obj.rhs(p,t,u,shape,"explicit");
            [k,cache]=obj.solveLinearStage(M,f,cache,2*numel(obj.Definition.c)+4);
        end
        function [Y,ki,ke,cache,report]=stage(obj,i,p,u,t,h,implicit,explicit,shape,cache)
            d=obj.Definition;base=u;
            for j=1:i-1,base=base+h*d.AI(i,j)*implicit{j};end
            for j=1:i,base=base+h*d.AE(i+1,j)*explicit{j};end
            ti=t+h*d.c(i+1);[M,cache]=obj.mass(p,ti,size(u,1),u,cache);a=h*d.AI(i,i);
            if a==0,Y=base;report=struct();
            else
                [Y,cache,report]=obj.solveImplicitStage(p,ti,a,M*base,u,shape,cache,2*i,"implicit",M);
                report=obj.verifyImplicitStage(p,ti,a,M*base,u,Y,shape,"implicit",M,report);
            end
            slot=2*numel(d.c)+4;
            [ki,cache]=obj.solveLinearStage(M,obj.rhs(p,ti,Y,shape,"implicit"),cache,slot);
            [ke,cache]=obj.solveLinearStage(M,obj.rhs(p,ti,Y,shape,"explicit"),cache,slot);
        end
        function result=finishStep(obj,u,h,ki,ke)
            result=u;d=obj.Definition;
            for j=1:numel(ki),result=result+h*d.bI(j)*ki{j};end
            for j=1:numel(ke),result=result+h*d.bE(j)*ke{j};end
        end
    end
end
