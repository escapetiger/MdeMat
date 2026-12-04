classdef SemiLagrangianAdvectionSolver < mdemat.application.hyperbolic.AdvectionSolver
    %SEMILAGRANGIANADVECTIONSOLVER Characteristic overlap transport stages.
    % Reflection uses the actual coupled transfer stage without a boundary lift.
    methods
        function obj=SemiLagrangianAdvectionSolver(space,integrator)
            obj@mdemat.application.hyperbolic.AdvectionSolver(space,integrator,"sldg");
        end
    end
    methods (Access=protected)
        function [linear,source,mass]=prepareSpatialOperator(obj,problem,velocity)
            assembly=obj.createAssembly(problem.BoundaryType);
            linear=[];source=[];mass=mdemat.custom.sldg.transferEquation(@transfer);
            function [lift,matrix]=transfer(tBegin,tEnd)
                assembly.reset();
                if nargout>1,matrix=obj.assembleTransfer(assembly,velocity,tBegin,tEnd);end
                lift=[];
                if problem.BoundaryType=="dirichlet"&&tBegin~=tEnd
                    lift=assembly.assembleVector(velocity,tBegin,tEnd, ...
                        @(x,varargin)boundaryAtTime(problem.BoundaryValue,x,varargin{:}));
                end
            end
        end
        function assembly=createAssembly(obj,boundaryType)
            assembly=mdemat.custom.sldg.SemiLagrangianAssembly(obj.Space,char(boundaryType));
        end
        function matrix=assembleTransfer(~,assembly,velocity,tBegin,tEnd)
            matrix=assembly.assembleMatrix(velocity,tBegin,tEnd);
        end
    end
end
function value=boundaryAtTime(callback,x,varargin)
if isempty(varargin),t=0;else,t=varargin{end};end
value=mdemat.application.internal.boundaryValues(callback,x,t);
end
