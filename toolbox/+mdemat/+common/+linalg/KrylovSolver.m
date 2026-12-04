classdef (Abstract) KrylovSolver < mdemat.common.linalg.LinearSolver
    %KRYLOVSOLVER Common action/budget/true-residual boundary, not one method.
    % Native kernels remain black boxes. FlexibleGmresSolver owns its own
    % Arnoldi stages; no superclass pretends to override native iterations.
    methods
        function obj=KrylovSolver(method,varargin),obj@mdemat.common.linalg.LinearSolver(method,varargin{:});end
    end
    methods (Access=protected)
        function cache=prepareOperator(obj,A),cache=obj.preparePreconditioner(A);end
    end
    methods (Sealed,Access=protected)
        function [x,report]=solveSystem(obj,A,b,cache)
            options=obj.methodOptions();
            if isempty(options.M1)&&isempty(options.M2)&&isempty(options.left)&&isempty(options.right)
                if strcmp(cache.type,'ichol'),options.M1=cache.data;options.M2=cache.data';
                elseif strcmp(cache.type,'ilu'),options.M1=cache.data.L;options.M2=cache.data.U;end
            end
method = obj.Method;
mustBeMember(method,["gmres","bicgstab","pcg","minres","symmlq", ...
    "bicgstabl","cgs","tfqmr","fgmres"]);
n = size(b,1); matrixOperator = isnumeric(A);
if matrixOperator
    validateattributes(A,{'single','double'},{'finite','size',[n,n]});
    if ~strcmp(class(A),class(b)), error('mdemat:linalg:NumericClass','A and b must have the same floating class.'); end
    rawAction = @(v) A*v;
    logNormA = logNorm1(A);
    normKind = 'computed-matrix-1-norm';
elseif isa(A,'function_handle') && isscalar(A)
    rawAction = A;
    logNormA = NaN;
    if ~isempty(options.operatorNormBound), logNormA = log(options.operatorNormBound); end
    normKind = 'caller-supplied-bound';
    if isnan(logNormA), normKind = 'unavailable'; end
else
    error('mdemat:linalg:InvalidOperator','Supply a square floating matrix or scalar linear action.');
end
if ~isempty(options.initial)
    if ~isequal(size(options.initial),size(b))
        error('mdemat:linalg:InitialShape','The initial iterate must match all RHS columns.');
    end
    if ~strcmp(class(options.initial),class(b)) || ~allfinite(options.initial)
        error('mdemat:linalg:InitialValue','The initial iterate must be finite and match the RHS floating class.');
    end
end
explicit = ~isempty(options.left) || ~isempty(options.right) || options.variableRight;
if explicit && (~isempty(options.M1) || ~isempty(options.M2))
    error('mdemat:linalg:PreconditionerConflict','Use either native factors or explicit inverse sides.');
end
if options.variableRight && method ~= "fgmres"
    error('mdemat:linalg:VariablePreconditioner','A variable right inverse requires method="fgmres".');
end
if options.variableRight && ~isa(options.right,'function_handle')
    error('mdemat:linalg:VariablePreconditioner','A variable right inverse must be a function handle.');
end
nativeRight = explicit && ismember(method,["bicgstab","bicgstabl","cgs","tfqmr"]) && isempty(options.left);
structuredLeft = explicit && ismember(method,["pcg","minres","symmlq"]) && isempty(options.right);
if explicit && ~ismember(method,["gmres","fgmres"]) && ~nativeRight && ~structuredLeft
    error('mdemat:linalg:PreconditionerCompatibility', ...
        'These native methods require their declared right or Hermitian-positive left inverse; arbitrary split transforms require GMRES/FGMRES.');
end
restart = min(options.restart,max(1,n));
bytes = 8;
if isa(b,'single'), bytes = 4; end
% A function action may produce complex vectors even for a real input. The
% complex estimate also bounds such a promotion without a probing matvec.
bytes = 2*bytes;
if ismember(method,["gmres","fgmres"])
    columns = 2*restart+9;
    visible = bytes*(double(n)*columns+(restart+1)*restart+5*restart+numel(b)+options.maxIter*restart+1);
else
    visible = bytes*(double(n)*18+numel(b)+3*options.maxIter+1);
end
if ~isfinite(visible) || visible > options.maxBytes
    error('mdemat:linalg:WorkspaceBudget','Estimated visible Krylov workspace (%g bytes) exceeds maxBytes.',visible);
end
validateInverse(options.M1,n,class(b)); validateInverse(options.M2,n,class(b));
validateInverse(options.left,n,class(b)); validateInverse(options.right,n,class(b));
x = zeros(size(b),'like',b);
records = cell(1,size(b,2));
for column = 1:size(b,2)
    operatorCalls = 0; leftCalls = 0; rightCalls = 0; callbackFailure = [];
    rhs = b(:,column);
    guess = [];
    if ~isempty(options.initial), guess = options.initial(:,column); end
    first = []; second = [];
    if ~isempty(options.M1), first = @applyNativeFirst; end
    if ~isempty(options.M2), second = @applyNativeSecond; end
    effectiveTol = options.tol;
    if method ~= "fgmres"
        % Only the native kernels impose this floor. Our flexible kernel
        % receives the requested tolerance, including an exact-zero target.
        effectiveTol = max(effectiveTol,double(eps(class(b))));
    end
    maxCycles = options.maxIter;
    if restart == n, maxCycles = min(maxCycles,max(1,n)); end
    totalIterations = NaN;
    reason = 'nativeReported'; historyScale = 1;
    try
        if n == 0 || ~any(rhs)
            candidate = zeros(size(rhs),'like',rhs);
            flag = 0; relative = 0; rawIterations = 0; residualVector = 0;
            totalIterations = 0; reason = 'converged';
        elseif method == "fgmres"
            if ~explicit
                % Native GMRES factors are both parts of its left inverse.
                leftAction = @nativeLeft;
            else
                leftAction = @applyLeft;
            end
            origin = guess;
            if isempty(origin), origin = zeros(size(rhs),'like',rhs); end
            [candidate,detail] = obj.flexibleSolve(@applyOperator,rhs,origin,leftAction,@applyRight, ...
                restart=restart,maxIter=maxCycles,tol=options.tol, ...
                absoluteTolerance=options.absoluteTolerance,solveId=column);
            flag = detail.flag; relative = detail.nativeRelativeResidual;
            rawIterations = detail.rawIterations; residualVector = detail.residualVector;
            totalIterations = detail.totalIterations; reason = detail.terminationReason;
            historyScale = detail.residualVectorNormalizationScale;
        elseif nativeRight || structuredLeft
            inverseAction = @applyLeft;
            if nativeRight, inverseAction = @(v)applyRight(v,struct()); end
            [candidate,flag,relative,rawIterations,residualVector] = obj.invokeNative(@applyOperator, ...
                rhs,effectiveTol,options.maxIter,inverseAction,[],guess);
        elseif explicit
            % A nonzero physical guess is treated as a correction; no inverse of
            % a caller-supplied inverse action is required to obtain coordinates.
            origin = guess;
            if isempty(origin), origin = zeros(size(rhs),'like',rhs); end
            transformedRhs = applyLeft(rhs-applyOperator(origin));
            transformed = @(v) applyLeft(applyOperator(applyRight(v,struct())));
            [correction,flag,relative,rawIterations,residualVector] = obj.invokeGmres(transformed, ...
                transformedRhs,restart,effectiveTol,maxCycles);
            candidate = origin+applyRight(correction,struct());
        elseif method == "gmres"
            [candidate,flag,relative,rawIterations,residualVector] = obj.invokeGmres(@applyOperator, ...
                rhs,restart,effectiveTol,maxCycles,first,second,guess);
        else
            [candidate,flag,relative,rawIterations,residualVector] = obj.invokeNative(@applyOperator, ...
                rhs,effectiveTol,options.maxIter,first,second,guess);
        end
    catch failure
        % MATLAB iterapp wraps action errors. Restore the original exception
        % (including user callbacks), rather than erasing its stable ID.
        if ~isempty(callbackFailure), rethrow(callbackFailure); end
        rethrow(failure);
    end
    residual = rhs-applyOperator(candidate);
    truth = residualReport(residual,rhs,candidate,options.tol,options.absoluteTolerance,logNormA);
    preconditionedRelative = NaN;
    if (explicit && ~nativeRight) || method == "fgmres"
        leftResidual = applyLeft(residual); leftRhs = applyLeft(rhs);
        if ~explicit, leftResidual = nativeLeft(residual); leftRhs = nativeLeft(rhs); end
        preconditionedRelative = normRatio(leftResidual,leftRhs);
    elseif method == "gmres"
        preconditionedRelative = normRatio(nativeLeft(residual),nativeLeft(rhs));
    end
    returnedIndex = rawIterations;
    if numel(rawIterations) == 2
        returnedIndex = max(0,(rawIterations(1)-1)*restart+rawIterations(2));
    end
    definition = 'native-original-equation-relative-residual';
    if ismember(method,["gmres","fgmres"])
        definition = 'native-fixed-left-preconditioned-relative-residual';
        if explicit && method == "gmres", definition = 'native-transformed-correction-relative-residual'; end
    elseif ismember(method,["minres","symmlq"])
        definition = 'native-method-specific-relative-residual';
    end
    kind = 'unavailable-native-total';
    if method == "fgmres" || totalIterations == 0, kind = 'exact-count'; end
    records{column} = struct('flag',flag,'converged',truth.converged, ...
        'relativeResidual',truth.relativeResidual,'trueResidualNorm',truth.trueResidualNorm, ...
        'workingLinearResidual',truth.trueResidualNorm, ...
        'preconditionedRelativeResidual',preconditionedRelative, ...
        'nativeRelativeResidual',relative,'nativeResidualDefinition',definition, ...
        'backwardResidual',truth.backwardResidual,'operatorNormKind',normKind, ...
        'iterations',returnedIndex,'rawIterations',rawIterations,'residualVector',residualVector, ...
        'residualVectorNormalizationScale',historyScale, ...
        'totalIterations',totalIterations,'iterationCountKind',kind, ...
        'operatorApplications',operatorCalls,'leftPreconditionerApplications',leftCalls, ...
        'rightPreconditionerApplications',rightCalls,'terminationReason',reason, ...
        'requestedTolerance',options.tol,'effectiveKrylovTolerance',effectiveTol, ...
        'estimatedVisibleBytes',visible);
    x(:,column) = candidate;
end
report = struct('method',char(method),'solverType',char(method),'preconditioner',cache.type,'isSpd',cache.isSpd,'converged',true,'flag',0, ...
    'relativeResidual',0,'backwardResidual',0,'iterations',0,'totalIterations',0, ...
    'operatorApplications',0,'preconditionerApplications',0,'rhsReports',[records{:}]);
if ~isempty(records)
    report.converged = all([report.rhsReports.converged]);
    report.flag = max([report.rhsReports.flag]);
    report.relativeResidual = max([report.rhsReports.relativeResidual]);
    report.backwardResidual = max([report.rhsReports.backwardResidual]);
    report.iterations = sum([report.rhsReports.iterations]);
    report.totalIterations = sum([report.rhsReports.totalIterations]);
    report.operatorApplications = sum([report.rhsReports.operatorApplications]);
    report.preconditionerApplications = sum([report.rhsReports.leftPreconditionerApplications])+ ...
        sum([report.rhsReports.rightPreconditionerApplications]);
end

    function value = applyOperator(v)
        operatorCalls = operatorCalls+1;
        try
            value = rawAction(v);
            if ~matrixOperator, checkColumn(value,v,'ActionShape'); end
        catch failure
            callbackFailure = failure; rethrow(failure);
        end
    end
    function value = applyLeft(v)
        value = v;
        if ~isempty(options.left)
            leftCalls = leftCalls+1; value = trackedInverse(options.left,v,struct(),false);
        end
    end
    function value = applyRight(v,inner)
        value = v;
        if ~isempty(options.right)
            rightCalls = rightCalls+1;
            value = trackedInverse(options.right,v,inner,options.variableRight);
        end
    end
    function value = applyNativeFirst(v)
        value = v;
        if ~isempty(options.M1)
            leftCalls = leftCalls+1; value = trackedInverse(options.M1,v,struct(),false);
        end
    end
    function value = applyNativeSecond(v)
        value = v;
        if ~isempty(options.M2)
            leftCalls = leftCalls+1; value = trackedInverse(options.M2,v,struct(),false);
        end
    end
    function value = nativeLeft(v)
        value = applyNativeSecond(applyNativeFirst(v));
    end
    function value = trackedInverse(raw,v,inner,variable)
        try
            value = inverse(raw,v,inner,variable);
        catch failure
            callbackFailure = failure; rethrow(failure);
        end
    end
        end
    end
    methods (Access=protected)
        function varargout=invokeGmres(obj,varargin)
            [varargout{1:nargout}]=obj.invokeNative(varargin{:});
        end
        function varargout=flexibleSolve(~,varargin) %#ok<INUSD>
            error('mdemat:linalg:MethodIdentity','Only FlexibleGmresSolver implements flexible Arnoldi.');
        end
    end
    methods (Abstract,Access=protected)
        [x,flag,rel,iter,resvec]=invokeNative(obj,varargin)
    end
end

function validateInverse(value,n,workClass)
if isempty(value) || isa(value,'decomposition'), return; end
if isa(value,'function_handle') && isscalar(value), return; end
if isnumeric(value) && isfloat(value) && isequal(size(value),[n,n]) && ...
        allfinite(value) && strcmp(class(value),workClass), return; end
error('mdemat:linalg:Preconditioner','Preconditioners must be matching finite matrices, decompositions, or scalar inverse actions.');
end

function result = inverse(value,v,inner,variable)
if isa(value,'function_handle')
    if variable, result = value(v,inner); else, result = value(v); end
else
    result = value\v;
end
checkColumn(result,v,'PreconditionerResult');
end

function checkColumn(value,prototype,identifier)
if ~isfloat(value) || ~isequal(size(value),size(prototype)) || ...
        ~strcmp(class(value),class(prototype)) || ~allfinite(value)
    error(['mdemat:linalg:',identifier], ...
        'Actions must return a finite matching column with the same floating class.');
end
end

function value = normRatio(a,b)
pivot = full(max([abs(real(a));abs(imag(a));abs(real(b));abs(imag(b));0]));
if pivot == 0, value = 0; return; end
denominator = norm(b/pivot);
value = norm(a/pivot)/denominator;
if denominator == 0, value = Inf; end
end
