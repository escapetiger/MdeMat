classdef RollbackSchemeProbe < mdemat.application.hyperbolic.UwdgScheme
    properties
        FailurePhase = ""
        Cache = 0
    end
    methods
        function obj=RollbackSchemeProbe()
            obj@mdemat.application.hyperbolic.UwdgScheme(config=struct('tFinal',.2,'dt',.1,'ic',1,'advection',1));
            obj.completeConstruction('RollbackSchemeProbe');
        end
        function state=initialize(obj,state)
            state=initialize@mdemat.application.hyperbolic.UwdgScheme(obj,state);obj.Cache=0;
        end
        function state=preStep(obj,state)
            state=preStep@mdemat.application.hyperbolic.UwdgScheme(obj,state);
            if obj.FailurePhase=="pre",obj.Cache=1;state.Dofs.U(:)=9;error('mdemat:test:Candidate','Candidate failure.');end
        end
        function state=step(obj,state)
            state=step@mdemat.application.hyperbolic.UwdgScheme(obj,state);obj.Cache=obj.Cache+1;
            if obj.FailurePhase=="replace",obj.TDisc=mdemat.common.dae.structured.BeIntegrator(.2);end
            if obj.FailurePhase=="step",state.Dofs.U(:)=9;error('mdemat:test:Candidate','Candidate failure.');end
        end
        function state=postStep(obj,state)
            state=postStep@mdemat.application.hyperbolic.UwdgScheme(obj,state);
            if obj.FailurePhase=="post",state.Dofs.U(:)=9;error('mdemat:test:Candidate','Candidate failure.');end
        end
    end
    methods (Access=protected)
        function value=captureMethodWorkspace(obj)
            value=struct('Parent',captureMethodWorkspace@mdemat.application.hyperbolic.UwdgScheme(obj),'Cache',obj.Cache);
        end
        function restoreMethodWorkspace(obj,value)
            restoreMethodWorkspace@mdemat.application.hyperbolic.UwdgScheme(obj,value.Parent);obj.Cache=value.Cache;
        end
    end
end
