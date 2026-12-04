classdef ConservationSolverProbe < mdemat.application.hyperbolic.ConservationLawSolver
    properties
        ReleaseProbe = []
        Variant = 1
        Proposals = 0
        InitialCalls = 0
        AssemblyCalls = 0
    end
    methods
        function obj=ConservationSolverProbe(varargin)
            obj@mdemat.application.hyperbolic.ConservationLawSolver(varargin{:});
        end
    end
    methods (Access=protected)
        function parameters=algorithmParameters(obj),parameters=struct('Variant',obj.Variant);end
        function value=proposeStep(obj,varargin)
            obj.Proposals=obj.Proposals+1;
            value=proposeStep@mdemat.application.hyperbolic.ConservationLawSolver(obj,varargin{:});
        end
        function value=projectInitial(obj,varargin)
            obj.InitialCalls=obj.InitialCalls+1;
            value=projectInitial@mdemat.application.hyperbolic.ConservationLawSolver(obj,varargin{:});
        end
        function value=createAssembly(obj,varargin)
            obj.AssemblyCalls=obj.AssemblyCalls+1;
            value=createAssembly@mdemat.application.hyperbolic.ConservationLawSolver(obj,varargin{:});
        end
    end
end
