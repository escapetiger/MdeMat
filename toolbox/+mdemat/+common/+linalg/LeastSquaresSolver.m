classdef LeastSquaresSolver < handle
    %LEASTSQUARESSOLVER Own a full-column-rank QR for repeated min||A*X-B||_F.
    %   Square systems use equivalent row equilibration. Tall systems only
    %   equilibrate columns, preserving the original unweighted LS objective.
    %   Multi-field RHS axes follow the equation axis. No normal equations.
    %   setMatrix validates/factors a candidate before replacing the old one.
    %   Derived constructors with factorization parameters call the parameterless
    %   superclass, establish those parameters, then call setMatrix explicitly.
    properties (SetAccess=private)
        Matrix = []
        IsPrepared (1,1) logical = false
        Factorizations (1,1) double = 0
    end
    properties (Access=private)
        Factor = struct()
        Running (1,1) logical = false
    end
    methods
        function obj=LeastSquaresSolver(matrix)
            if nargin>0,obj.setMatrix(matrix);end
        end

        function setMatrix(obj,matrix)
            obj.assertIdle();
            if obj.IsPrepared&&strcmp(class(matrix),class(obj.Matrix))&& ...
                    issparse(matrix)==issparse(obj.Matrix)&&isreal(matrix)==isreal(obj.Matrix)&& ...
                    isequal(matrix,obj.Matrix)
                return;
            end
            obj.Running=true;guard=onCleanup(@()obj.endOperation()); %#ok<NASGU>
            candidate=obj.factorizeDesign(matrix);
            % Validate the declared QR record without calling the derived apply stage.
            mdemat.common.linalg.solveLeastSquaresFactor(candidate,zeros(size(matrix,1),0,'like',matrix));
            if candidate.Rows~=size(matrix,1)||size(candidate.R,2)~=size(matrix,2)
                error('mdemat:linalg:InvalidFactor','The QR factor must describe the current matrix axes.');
            end
            obj.Matrix=matrix;obj.Factor=candidate;
            obj.IsPrepared=true;obj.Factorizations=obj.Factorizations+1;
        end

        function [coefficients,report]=solve(obj,values)
            obj.assertIdle();
            if ~obj.IsPrepared
                error('mdemat:linalg:UnpreparedLeastSquares','Set a full-column-rank matrix before solving.');
            end
            if ~isnumeric(values)||size(values,1)~=size(obj.Matrix,1)||any(~isfinite(values),'all')
                error('mdemat:linalg:RightHandSideShape','Supply finite right-hand sides with one row per equation.');
            end
            obj.Running=true;guard=onCleanup(@()obj.endOperation()); %#ok<NASGU>
            coefficients=obj.solveFactor(obj.Factor,values);
            shape=size(values);
            if ~isfloat(coefficients)||~isequal(size(coefficients),[size(obj.Matrix,2),shape(2:end)])|| ...
                    any(~isfinite(coefficients),'all')
                error('mdemat:linalg:LeastSquaresResult','The actual solve stage must return finite coefficient-by-field values.');
            end
            if nargout>1
                residual=obj.Matrix*reshape(coefficients,size(obj.Matrix,2),[])- ...
                    reshape(values,size(obj.Matrix,1),[]);
                report=struct('Method','equilibrated-pivoted-QR', ...
                    'ResidualNorm',norm(residual,'fro'),'Rows',size(obj.Matrix,1), ...
                    'Columns',size(obj.Matrix,2),'Factorizations',obj.Factorizations, ...
                    'FullColumnRank',true,'Algorithm',class(obj));
            end
        end

        function reset(obj)
            %RESET Release the operator/factor and reset this workspace's count.
            obj.assertIdle();
            obj.Matrix=[];obj.Factor=struct();obj.IsPrepared=false;obj.Factorizations=0;
        end
    end
    methods (Access=protected)
        function factor=factorizeDesign(~,matrix)
            factor=mdemat.common.linalg.factorLeastSquares(matrix);
        end
        function values=solveFactor(~,factor,rhs)
            % Private value factor was fully certified before publication.
            values=applyQrFactor(factor,rhs);
        end
    end

    methods (Access=private)
        function assertIdle(obj)
            if obj.Running,error('mdemat:linalg:LeastSquaresBusy','An active QR operation cannot overlap, reset or replace its matrix.');end
        end
        function endOperation(obj),obj.Running=false;end
    end
end
