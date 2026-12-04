classdef FlexibleGmresSolver < mdemat.common.linalg.KrylovSolver
    %FLEXIBLEGMRESSOLVER Fixed-left, flexible-right restarted GMRES.
    % z_j=B_R,j*v_j; w_j=B_L*A*z_j; physical updates use the stored Z.
    methods
        function obj=FlexibleGmresSolver(varargin),obj@mdemat.common.linalg.KrylovSolver("fgmres",varargin{:});end
    end
    methods (Access=protected)
        function candidate=createCopy(obj),candidate=mdemat.common.linalg.FlexibleGmresSolver(obj.settings());end
        function [x,detail]=flexibleSolve(obj,action,b,initial,left,right,options)
            arguments
                obj
                action (1,1) function_handle
                b
                initial
                left (1,1) function_handle
                right (1,1) function_handle
                options.restart (1,1) double
                options.maxIter (1,1) double
                options.tol (1,1) double
                options.absoluteTolerance (1,1) double
                options.solveId (1,1) double=1
            end
n = numel(b);
m = min(options.restart, max(n,1));
x = initial;
% An equivalent common amplitude scaling prevents finite large components
% from producing beta=Inf. Ordinary-size solves keep their original path.
normalization = 1;
magnitude = max([abs(real(b));abs(imag(b));0]);
if magnitude > sqrt(realmax(class(b))), normalization = magnitude; end
image = action(x);
residual = b-image;
workResidual = b/normalization-image/normalization;
truth = residualReport(residual,b,x,options.tol,options.absoluteTolerance,NaN);
preconditionedB = left(b/normalization);
base = norm(preconditionedB);
resvec = zeros(options.maxIter*m+1,1);
resvec(1) = norm(left(workResidual));
steps = 0;
flag = 1;
raw = [0,0];
reason = 'iterationLimit';
if truth.converged
    flag = 0; reason = 'converged';
else
    for cycle = 1:options.maxIter
        r = left(workResidual);
        beta = norm(r);
        if ~isfinite(beta)
            flag = 4; reason = 'arithmeticRange'; break;
        elseif beta == 0
            flag = 4; reason = 'invalidPreconditioner'; break;
        end
        [V,Z,H,rotations,transformedRhs]=obj.restartCycle(n,m,b);
        transformedRhs(1) = beta;
        V(:,1) = r/beta;
        origin = x;
        for inner = 1:m
            context = struct('linearSolveId',options.solveId,'cycle',cycle,'iteration',inner,'totalIteration',steps+1);
            Z(:,inner) = right(V(:,inner),context);
            w = left(action(Z(:,inner))/normalization);
            [w,coefficients,before]=obj.arnoldiStep(V,w,inner);
            H(1:inner,inner)=coefficients;
            H(inner+1,inner) = norm(w);
            breakdown = H(inner+1,inner) <= eps(class(b))*max(before,realmin(class(b)));
            if ~breakdown, V(:,inner+1) = w/H(inner+1,inner); end
            for k = 1:inner-1
                H(k:k+1,inner) = rotate(rotations(:,k),H(k:k+1,inner));
            end
            [rotation, diagonal] = givens(H(inner,inner),H(inner+1,inner));
            rotations(:,inner) = rotation;
            H(inner,inner) = diagonal;
            H(inner+1,inner) = 0;
            transformedRhs(inner:inner+1) = rotate(rotation,transformedRhs(inner:inner+1));
            steps = steps+1;
            raw = [cycle,inner];
            if any(~isfinite(H(1:inner,1:inner)),'all') || any(diag(H(1:inner,1:inner)) == 0)
                flag = 4; reason = 'breakdown'; resvec(steps+1) = resvec(steps); break;
            end
            coefficients = H(1:inner,1:inner)\transformedRhs(1:inner);
            candidate = obj.updateCandidate(origin,Z(:,1:inner),coefficients);
            image = action(candidate);
            candidateResidual = b-image;
            candidateWorkResidual = b/normalization-image/normalization;
            truth = residualReport(candidateResidual,b,candidate,options.tol, ...
                options.absoluteTolerance,NaN);
            resvec(steps+1) = norm(left(candidateWorkResidual));
            x = candidate;
            workResidual = candidateWorkResidual;
            if truth.converged
                flag = 0; reason = 'converged'; break;
            end
            if breakdown
                flag = 4; reason = 'breakdown'; break;
            end
        end
        if flag == 0 || flag == 4, break; end
    end
end
resvec = resvec(1:steps+1);
relative = resvec(end)/base;
if base == 0
    relative = Inf;
    if resvec(end) == 0, relative = 0; end
end
detail = struct('flag',flag,'nativeRelativeResidual',relative, ...
    'rawIterations',raw,'residualVector',resvec,'totalIterations',steps, ...
    'terminationReason',reason,'residualVectorNormalizationScale',normalization);
        end
        function [V,Z,H,rotations,rhs]=restartCycle(~,n,m,b)
            V=zeros(n,m+1,'like',b);Z=zeros(n,m,'like',b);H=zeros(m+1,m,'like',b);
            rotations=zeros(2,m,'like',b);rhs=zeros(m+1,1,'like',b);
        end
        function [w,h,before]=arnoldiStep(obj,V,w,inner)
            before=norm(w);[w,h]=obj.orthogonalize(V(:,1:inner),w,before);
        end
        function [w,h]=orthogonalize(~,V,w,before)
            h=zeros(size(V,2),1,'like',w);
            for pass=1:2
                for k=1:size(V,2),value=V(:,k)'*w;h(k)=h(k)+value;w=w-V(:,k)*value;end
                if pass==1&&norm(w)>=.7*before,break;end
            end
        end
        function candidate=updateCandidate(~,origin,Z,coefficients),candidate=origin+Z*coefficients;end
        function varargout=invokeNative(~,varargin) %#ok<INUSD>
            error('mdemat:linalg:MethodIdentity','Flexible GMRES uses its owned Arnoldi kernel.');
        end
    end
end

function [rotation,r] = givens(a,b)
% A complex unitary Givens rotation [c,s;-conj(s),c].
if b == 0
    rotation = [ones(1,'like',a);zeros(1,'like',a)]; r = a;
elseif a == 0
    rotation = [zeros(1,'like',a);conj(b)/abs(b)]; r = abs(b);
else
    scale = max(abs(a),abs(b));
    magnitude = scale*sqrt((abs(a)/scale)^2+(abs(b)/scale)^2);
    phase = a/abs(a);
    rotation = [abs(a)/magnitude;phase*conj(b)/magnitude];
    r = phase*magnitude;
end
end

function result = rotate(rotation,value)
c = rotation(1); s = rotation(2);
result = [c*value(1)+s*value(2);-conj(s)*value(1)+c*value(2)];
end
