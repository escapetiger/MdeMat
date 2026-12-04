classdef DirectSolver < mdemat.common.linalg.LinearSolver
    %DIRECTSOLVER Native reusable factorization, with true Ax=b acceptance.
    methods
        function obj=DirectSolver(varargin),obj@mdemat.common.linalg.LinearSolver("direct",varargin{:});end
    end
    methods (Access=protected)
        function candidate=createCopy(obj),candidate=mdemat.common.linalg.DirectSolver(obj.settings());end
        function cache=prepareOperator(obj,A)
            if ~isfloat(A),error('mdemat:linalg:InvalidOperator','Direct factorization requires a numeric matrix.');end
            cache=struct('type','auto','data',obj.factorizeSystem(A),'isSpd',false, ...
                'setupSeconds',0,'preconditionerFailure','','logNormA',logNorm1(A));
        end
        function factor=factorizeSystem(obj,A)
            if issparse(A)&&~isequal(obj.LuPivotTolerance,[.1,.001])
                factor=decomposition(A,'lu',LUPivotTolerance=obj.LuPivotTolerance);
            else
                factor=decomposition(A);
            end
        end
        function x=solveFactoredSystem(~,factor,b),x=factor\b;end
        function name=factorType(~,factor)
            if isa(factor,'decomposition'),name=char(factor.Type);else,name=class(factor);end
        end
    end
    methods (Sealed,Access=protected)
        function [x,stats]=solveSystem(obj,A,rhs,cache)
                x = obj.solveFactoredSystem(cache.data,rhs);
                % The bound matrix has one preparation owner, just as its
                % native factorization does. Derived preparation stages that
                % supply their own cache may omit this optional derived norm.
                if isfield(cache,'logNormA'),logNormA=cache.logNormA;
                else,logNormA=logNorm1(A);end
                count=size(rhs,2);tolerance=obj.KrylovOpts.tol;absolute=obj.AbsoluteTolerance;
                if count==1
                    % The common scalar-RHS path needs no block indices,
                    % policy copy or cell array of one diagnostic record.
                    residual=rhs-A*x;
                    reports=residualReport(residual,rhs,x,tolerance,absolute,logNormA);
                    reports.flag=double(~reports.converged);reports.iterations=0;
                else
                    records=cell(1,count);
                    if issparse(A)||issparse(rhs)||issparse(x)||(tolerance==0&&absolute==0)
                        % Sparse matvecs keep each RHS in its small local
                        % workspace. Batching them adds full-width slices
                        % without dense-GEMM data reuse. Exact-zero tests
                        % also retain the original GEMV association.
                        for column=1:count
                            candidate=x(:,column);b=rhs(:,column);
                            residual=b-A*candidate;
                            truth=residualReport(residual,b,candidate,tolerance,absolute,logNormA);
                            truth.flag=double(~truth.converged);truth.iterations=0;
                            records{column}=truth;
                        end
                    else
                        % Only dense multi-RHS products benefit from GEMM.
                        % All legal DirectSolver matrices are square (the
                        % base binding validates this). 64*n conservatively
                        % accounts for complex RHS/candidate slices, product
                        % and residual, excluding native BLAS workspace.
                        policy=obj.methodOptions();budget=min(8*1024^2,policy.maxBytes);
                        width=max(1,floor(budget/(64*max(1,size(rhs,1)))));
                        for first=1:width:count
                            columns=first:min(count,first+width-1);
                            residual=rhs(:,columns)-A*x(:,columns);
                            for index=1:numel(columns)
                                column=columns(index);
                                truth=residualReport(residual(:,index),rhs(:,column),x(:,column), ...
                                    tolerance,absolute,logNormA);
                                truth.flag=double(~truth.converged);truth.iterations=0;
                                records{column}=truth;
                            end
                        end
                    end
                    reports=[records{:}];
                end
                stats = struct('method', 'direct', 'solverType', 'decomposition', ...
                    'decompositionType', obj.factorType(cache.data), ...
                    'rhsReports', reports, ...
                    'converged', all([reports.converged]), ...
                    'relativeResidual', max([reports.relativeResidual]), ...
                    'backwardResidual', max([reports.backwardResidual]), ...
                    'flag', double(any(~[reports.converged])), 'iterations', 0);

        end
    end
end
