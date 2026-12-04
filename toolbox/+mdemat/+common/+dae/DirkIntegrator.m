classdef DirkIntegrator < mdemat.common.dae.DaeIntegrator
    %DIRKINTEGRATOR Residual stiffly accurate positive-diagonal DIRK.
    methods
        function obj=DirkIntegrator(definition)
            definition=mdemat.common.ode.validateMethodData(definition,"dirk");
            obj@mdemat.common.dae.DaeIntegrator(definition);
        end
    end
    methods (Access=protected)
        function [candidate,work,info]=step(obj,p,accepted,t,h,work)
            [u,work]=obj.prepareStep(p,accepted,t,h,work);d=obj.Definition;
            slopes=cell(1,numel(d.c));result=u;reports={};
            for i=1:numel(d.c)
                [result,slopes{i},report]=obj.stage(i,p,u,t,h,slopes,result,size(accepted));
                reports{end+1}=report;
            end
            [candidate,work,info]=obj.completeStep(result,slopes{end},accepted,t,work,reports);
        end
        function [Y,k,report]=stage(obj,i,p,u,t,h,slopes,guess,shape)
            d=obj.Definition;base=u;
            for j=1:i-1,base=base+h*d.A(i,j)*slopes{j};end
            a=h*d.A(i,i);[Y,report]=obj.solveStage(p,t+h*d.c(i),a,base,guess,shape);
            report=obj.verifyStage(p,t+h*d.c(i),a,base,Y,shape,report);k=(Y-base)/a;
        end
    end
end
