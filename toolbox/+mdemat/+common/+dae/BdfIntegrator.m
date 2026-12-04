classdef BdfIntegrator < mdemat.common.dae.DaeIntegrator
    %BDFINTEGRATOR Residual variable-step BDF, with explicit startup operation.
    methods
        function obj=BdfIntegrator(definition)
            definition=mdemat.common.ode.validateMethodData(definition,"bdf");
            obj@mdemat.common.dae.DaeIntegrator(definition);
        end
    end
    methods (Access=protected)
        function [candidate,work,info]=step(obj,p,accepted,t,h,work)
            [u,work]=obj.prepareStep(p,accepted,t,h,work);order=min(obj.Definition.Steps,numel(work.History)+1);
            startup="sdirk3";if isfield(p,'Startup'),startup=string(p.Startup);end
            if ~ismember(startup,["sdirk3","legacy"]),error('mdemat:dae:InvalidStartup','Choose sdirk3 or legacy startup.');end
            if obj.Definition.Steps==3&&order<3&&startup=="sdirk3"
                [result,derivative,info]=obj.advanceStartup(p,accepted,t,h);reports=info.InnerReport.StageReports;
            else
                if isempty(work.Times),increments=[];else,increments=[t-work.Times(1),-diff(work.Times)];end
                [alpha,beta]=obj.setCoefficients(h,increments,order);past=[{accepted},work.History];base=zeros(size(u),'like',u);
                for j=1:order,base=base-alpha(j)*past{j}(:);end
                [result,report]=obj.stage(p,t+h,h*beta,base,u,size(accepted));reports={report};derivative=(result-base)/(h*beta);
            end
            [candidate,work,info]=obj.completeStep(result,derivative,accepted,t,work,reports);
        end
        function [alpha,beta]=setCoefficients(~,h,previous,order)
            [alpha,beta]=mdemat.common.ode.bdfCoefficients(h,previous,order);
        end
        function [Y,report]=stage(obj,p,t,a,base,guess,shape)
            [Y,report]=obj.solveStage(p,t,a,base,guess,shape);
            report=obj.verifyStage(p,t,a,base,Y,shape,report);
        end
        function starter=createStarter(~)
            starter=mdemat.common.dae.Sdirk3Integrator();
        end
        function [Y,derivative,info]=advanceStartup(obj,p,u,t,h)
            starter=obj.createStarter();p=rmfield(p,'Method');if isfield(p,'Tableau'),p=rmfield(p,'Tableau');end
            [Y,work,info]=starter.applySubflow(p,u,t,h,[]);derivative=work.Derivative(:);
        end
    end
end
