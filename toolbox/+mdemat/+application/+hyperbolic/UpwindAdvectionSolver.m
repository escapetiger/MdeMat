classdef UpwindAdvectionSolver < mdemat.application.hyperbolic.AdvectionSolver
    %UPWINDADVECTIONSOLVER Conservative scalar or reflected multi-velocity DG.
    % The same owner stages assemble a coupled spatial-fast velocity block.
    methods
        function obj=UpwindAdvectionSolver(space,integrator)
            obj@mdemat.application.hyperbolic.AdvectionSolver(space,integrator,"uwdg");
        end
    end
    methods (Access=protected)
        function [linear,source,mass]=prepareSpatialOperator(obj,problem,velocity)
            assembly=obj.createAssembly(problem.BoundaryType);
            linear=-obj.assembleTransport(assembly,velocity);source=[];mass=[];
            if problem.BoundaryType=="dirichlet"
                source=@(~,t)-assembly.assembleVector(velocity,velocity, ...
                    @(x)mdemat.application.internal.boundaryValues(problem.BoundaryValue,x,t));
            end
        end
        function assembly=createAssembly(obj,boundaryType)
            assembly=mdemat.custom.dg.UpwindAssembly(obj.Space,char(boundaryType));
        end
        function matrix=assembleTransport(~,assembly,velocity)
            matrix=assembly.assembleMatrix(velocity);
        end
    end
end
