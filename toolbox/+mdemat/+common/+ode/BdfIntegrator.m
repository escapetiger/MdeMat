classdef BdfIntegrator < mdemat.common.ode.OdeIntegrator
    %BDFINTEGRATOR Nonuniform BDF with method-owned accepted history.
    methods
        function obj=BdfIntegrator(definition)
            definition=mdemat.common.ode.validateMethodData(definition,"bdf");
            obj@mdemat.common.ode.OdeIntegrator(definition);
        end
    end
    methods (Access=protected)
        function [candidate,work,info]=step(obj,p,accepted,t,h,work)
            [u,work]=obj.prepareStep(accepted,t,h,work);order=min(obj.Definition.Steps,numel(work.History)+1);
            startup="sdirk3";if isfield(p,'Startup'),startup=string(p.Startup);end
            if ~ismember(startup,["sdirk3","legacy"]),error('mdemat:ode:InvalidStartup','Choose sdirk3 or legacy startup.');end
            if obj.Definition.Steps==3&&order<3&&startup=="sdirk3"
                [result,cache,first]=obj.advanceStartup(p,accepted,t,h);reports=first.InnerReport.StageReports;
                obj.EvaluationCounts=[first.InnerReport.RhsEvaluations,first.InnerReport.MassEvaluations];
            else
                if isempty(work.Times),pastSteps=[];else,pastSteps=[t-work.Times(1),-diff(work.Times)];end
                [alpha,beta]=obj.setCoefficients(h,pastSteps,order);
                past=[{accepted},work.History];base=zeros(size(u),'like',u);
                for j=1:order,base=base-alpha(j)*reshape(past{j},size(u));end
                [M,cache]=obj.mass(p,t+h,size(u,1),u,work.Cache);
                [result,cache,report]=obj.stage(p,t+h,h*beta,M*base,u,size(accepted),cache,M);reports={report};
            end
            [candidate,work,info]=obj.completeStep(result,accepted,t,work,cache,reports);
        end
        function [alpha,beta]=setCoefficients(~,h,previous,order)
            [alpha,beta]=mdemat.common.ode.bdfCoefficients(h,previous,order);
        end
        function [Y,cache,report]=stage(obj,p,t,a,base,guess,shape,cache,M)
            [Y,cache,report]=obj.solveImplicitStage(p,t,a,base,guess,shape,cache,2,"all",M);
            report=obj.verifyImplicitStage(p,t,a,base,guess,Y,shape,"all",M,report);
        end
        function starter=createStarter(~)
            starter=mdemat.common.ode.Sdirk3Integrator();
        end
        function [result,cache,info]=advanceStartup(obj,p,u,t,h)
            starter=obj.createStarter();p=rmfield(p,'Method');if isfield(p,'Tableau'),p=rmfield(p,'Tableau');end
            [result,work,info]=starter.applySubflow(p,u,t,h,[]);cache=work.Cache;
        end
    end
end
