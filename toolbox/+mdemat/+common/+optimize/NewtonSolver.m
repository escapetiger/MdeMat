classdef NewtonSolver < handle
    %NEWTONSOLVER Explicit-Jacobian F(x)=0 with protected numerical stages.
    % A single accepted-point loop serves direct and Krylov Newton variants.
    % Jv for complex variables is complex-linear; realify non-holomorphic F.
    properties (SetAccess=private)
        Options (1,1) struct
        LinearMethod=[]
        Solution=[]
        Residual=[]
        Report (1,1) struct=struct()
        Status (1,1) string="READY"
    end
    properties (Access=private)
        Running (1,1) logical=false
        InitialLinearSettings=[]
        InitialLinearIdentity=[]
    end
    methods
        function obj=NewtonSolver(varargin)
            [obj.Options,obj.LinearMethod]=rootPatch(varargin{:});
            if ~isempty(obj.LinearMethod)&&~isa(obj.LinearMethod,'mdemat.common.linalg.LinearSolver')
                error('mdemat:optimize:LinearMethod','linearSolver must be a concrete linear method.');
            end
            if ~isempty(obj.LinearMethod)
                obj.InitialLinearSettings=obj.LinearMethod.settings();obj.InitialLinearIdentity=obj.LinearMethod.identity();
            end
            if isa(obj.LinearMethod,'mdemat.common.linalg.KrylovSolver')
                actual=obj.LinearMethod.settings();
                if isfield(obj.Options,'krylov')&&lower(string(obj.Options.krylov))~=obj.LinearMethod.Method
                    error('mdemat:optimize:LinearMethod','Legacy Krylov selector conflicts with the supplied concrete method.');
                end
                obj.Options.krylov=obj.LinearMethod.Method;
                if ~isfield(obj.Options,'krylovOpts'),obj.Options.krylovOpts=struct();end
                for pair={"tol","tol";"maxIt","maxIter";"restart","restart";"absoluteTolerance","absoluteTolerance"}.'
                    if ~isfield(obj.Options.krylovOpts,pair{1}),obj.Options.krylovOpts.(pair{1})=actual.(pair{2});end
                end
                if ~isfield(obj.Options,'preconditioner')&&(~isempty(actual.left)||~isempty(actual.right))
                    side="left";if isempty(actual.left),side="right";elseif ~isempty(actual.right),side="split";end
                    obj.Options.preconditioner=struct('side',side,'left',actual.left,'right',actual.right,'variableRight',actual.variableRight);
                end
                for name={'M1','M2'}
                    if ~isfield(obj.Options.krylovOpts,name{1})&&~isempty(actual.(name{1})),obj.Options.krylovOpts.(name{1})=actual.(name{1});end
                end
            end
        end
    end
    methods (Sealed)
        function [solution,report]=solve(obj,callback,initial)
            obj.assertIdle();obj.clearRun();obj.Running=true;obj.Status="RUNNING";guard=onCleanup(@()obj.endRun());
            try
                [solution,report]=obj.solveProblem(callback,initial);
                obj.Solution=solution;obj.Report=report;
                if report.converged,obj.Status="CONVERGED";else,obj.Status="NOT_CONVERGED";end
            catch failure
                obj.Status="FAILED";obj.Report.converged=false;obj.Report.terminationReason='exception';
                obj.Report.Error=struct('Identifier',failure.identifier,'Message',failure.message);rethrow(failure);
            end
        end
    end
    methods
        function reset(obj),obj.assertIdle();obj.clearRun();end
        function value=identity(obj),value=rootIdentityData(obj.methodIdentity());end
        function record=descriptor(obj),record=mdemat.common.optimize.describeSolver(obj);end
        function candidate=cloneConfiguration(obj)
            obj.assertIdle();candidate=obj.createCopy();
            if ~strcmp(class(candidate),class(obj))||~isequaln(candidate.identity(),obj.identity())
                error('mdemat:optimize:PolicyIdentity','Configuration copies must retain exact concrete method and parameters.');
            end
        end
        function linear=linearConfiguration(obj)
            linear=[];
            if ~isempty(obj.LinearMethod)
                linear=obj.LinearMethod.cloneConfiguration();linear.setOptions(obj.InitialLinearSettings);
            end
        end
    end
    methods (Access=protected)
        function value=methodIdentity(obj)
            value=struct('Class',class(obj),'Method',obj.algorithmName(),'Version',1, ...
                'Options',obj.Options,'LinearMethod',obj.InitialLinearIdentity);
        end
        function candidate=createCopy(obj)
            controls=obj.Options;linear=obj.linearConfiguration();
            if ~isempty(linear),controls.linearSolver=linear;end
            candidate=mdemat.common.optimize.NewtonSolver(controls);
        end
        function value=applyPreconditioner(~,raw,v,inner,variable)
            if isa(raw,'function_handle')
                if variable,value=raw(v,inner);else,value=raw(v);end
            else
                value=raw\v;
            end
        end
        function resetMethodState(~)
        end
        function name=algorithmName(~),name="newton";end
        function value=usesExplicitJacobian(~,~),value=true;end
        function solver=linearSolverForRun(obj,options,x)
            if isempty(obj.LinearMethod)
                solver=mdemat.common.linalg.DirectSolver(tol=max(options.krylovOpts.tol,double(eps(class(x)))),absoluteTolerance=options.krylovOpts.absoluteTolerance);
            else
                solver=obj.LinearMethod;
            end
        end
        function [delta,report]=computeDirection(~,solver,operator,rhs,~)
            [delta,report]=solver.solve(A=operator,b=rhs,failOnFailure=false);
        end
        function matrix=linearize(~,point,base,options,difference)
            if ~isempty(options.jacobian),matrix=options.jacobian;
            elseif ~isempty(options.jacFun),matrix=options.jacFun(point);
            else
                matrix=difference(point,base);
            end
        end
        function value=jacobianAction(~,v,point,base,matrix,useMatrix,options,difference,outputScale)
            % OUTPUTSCALE declares the derivative output units. Difference
            % quotients scale residual samples before division, so a finite
            % working Jv need not materialize an overflowing physical Jv.
            if useMatrix,value=matrix*v;
            elseif ~isempty(options.jvFun),value=options.jvFun(v,point,base);
            else
                value=difference(v,point,base,false,outputScale);return;
            end
            if any(outputScale~=1),value=rootScaled(value,outputScale);end
        end
        function eta=updateForcing(~,iteration,current,previous,old,forcing)
            eta=forcingValue(iteration,current,previous,old,forcing);
        end
        function [candidate,F,accepted,reason,trials]=searchTrial(~,varargin)
            [candidate,F,accepted,reason,trials]=rootLineSearch(varargin{:});
        end
        function yes=updatePreconditioner(~,iteration,p,hasPrepared)
            yes=~hasPrepared||p.update=="everyouter"||(p.update=="interval"&&mod(iteration-1,p.updateEvery)==0);
        end
        function [prepared,state]=setupPreconditioner(~,context,previous,setup)
            [prepared,state]=setup(context,previous);
        end
        function afterAccepted(~,~,~,~)
            % Notification only: the owner has already committed x/F/counts.
        end
        function [x,stats]=solveProblem(obj,residual,initial)
            if ~isa(residual,'function_handle') || ~isscalar(residual)
                error('mdemat:optimize:Callback','F must be a scalar function handle.');
            end
            obj.resetMethodState();
            if ~isempty(obj.LinearMethod),obj.LinearMethod.setOptions(obj.InitialLinearSettings);end
            algorithm=obj.algorithmName();
            options = rootOptions(algorithm,initial,obj.Options);
            x = initial(:); n = numel(x);
            functionCalls = 0; jacobianCalls = 0; jacobianRefreshes = 0; jvCalls = 0;
            empiricalPassed = false; schemesUsed = strings(1,0);
            F = evaluate(x);
            if ~allfinite(F), error('mdemat:optimize:Residual','The initial residual must be finite.'); end
            stats = rootStats(algorithm,F,options);
            logR = rootLogNorm(F,options.residualScale); initialLogR = logR;
            reason = "maxIterations"; growing = 0;
            etaPrevious = options.forcing.eta0; previousLogR = logR;
            explicit = obj.usesExplicitJacobian(options);
            J = []; jacobianPoint = []; currentMatrix = false;
            modelSource = "none";
            prepared = struct('left',options.preconditioner.left,'right',options.preconditioner.right);
            setupState = []; hasPrepared = false;
            leftMatrix = []; rightMatrix = [];
            linearSolver=obj.linearSolverForRun(options,x);
            obj.commitAccepted(x,F,stats);
            if rootConverged(F,logR,initialLogR,options), reason = "converged";
            else
                for iteration = 1:options.maxIter
                    eta = obj.updateForcing(iteration,logR,previousLogR,etaPrevious,options.forcing);
                    validateattributes(eta,{'double'},{'real','finite','scalar','>=',0,'<',1});
                    if max(log(eta),log(options.forcing.absoluteTolerance)-logR) >= 0
                        reason = "linearAccuracyLimit"; break;
                    end
                    currentMatrix = false;
                    empiricalPassed = false;
                    try
                        if explicit && ~isempty(options.jacobian) && ~isempty(J)
                            % A caller-declared constant matrix is current everywhere.
                            currentMatrix = true; jacobianPoint = x;
                        elseif explicit && refreshJacobian(iteration,options.jacobianUpdate,isempty(J))
                            J = obtainJacobian(x,F); jacobianPoint = x; currentMatrix = true;
                        elseif explicit
                            currentMatrix = isequal(jacobianPoint,x);
                        end
                        if explicit
                            modelSource = "explicit";
                            if isempty(options.jacFun) && isempty(options.jacobian), modelSource = "finite-difference"; end
                            if ~currentMatrix, modelSource = "explicit-lagged"; end
                        elseif ~isempty(options.jvFun)
                            modelSource = "user-jv";
                        else
                            modelSource = "finite-difference";
                        end
                        % L/R are represented by scale vectors plus optional sparse
                        % equilibration/reordering matrices, without dense diagonals.
                        leftMatrix = []; rightMatrix = []; physicalScaledMatrix=[];
                        if explicit
                            workMatrix = scaleJacobian(J);physicalScaledMatrix=workMatrix;
                            if options.equilibrate
                                [P,R,C] = equilibrate(workMatrix);
                                leftMatrix = R*P; rightMatrix = C;
                                equilibrated = leftMatrix*workMatrix*rightMatrix;
                                order = permutation(equilibrated,options.reorderingMethod);
                                leftMatrix = leftMatrix(order,:);
                                rightMatrix = rightMatrix(:,order);
                                workMatrix = leftMatrix*workMatrix*rightMatrix;
                            end
                            workOperator = workMatrix;
                        else
                            workOperator = @workingAction;
                        end
                        rhs = -applyLeftMap(F);
                        stats.estimatedJacobianBytes = max(stats.estimatedJacobianBytes,matrixBytes(J));
                        if explicit, stats.jacobianNnz = nnz(J); end
                            p = options.preconditioner;
                            needsSetup = obj.updatePreconditioner(iteration,p,hasPrepared);
                            if ~isempty(p.setup) && needsSetup
                                context = struct('x',x,'F',F,'jacobian',@(varargin)setupJacobian(x,F,J,explicit,varargin{:}), ...
                                    'jv',@(v)boundAction(v,x,F,J,explicit),'outerIteration',iteration, ...
                                    'variableScale',options.variableScale,'residualScale',options.residualScale, ...
                                    'coordinates','working: A=L*J*R, rhs=-L*F, physicalStep=R*delta', ...
                                    'applyLeftMap',@(v)fixedLeft(v,options.residualScale,leftMatrix), ...
                                    'applyRightMap',@(v)fixedRight(v,options.variableScale,rightMatrix));
                                [prepared,setupState] = obj.setupPreconditioner(context,setupState,p.setup);
                                if ~isstruct(prepared) || ~isscalar(prepared) || ...
                                        ~isequal(sort(fieldnames(prepared)),{'left';'right'})
                                    error('mdemat:optimize:PreconditionerSetup','setup must return exactly left/right inverse fields.');
                                end
                                stats.preconditionerSetups = stats.preconditionerSetups+1;
                                hasPrepared = true;
                            end
                            validateSides(prepared,p,n,class(x));
                            M1 = legacyInverse(options.krylovOpts.M1);
                            M2 = legacyInverse(options.krylovOpts.M2);
                            if ~isempty(leftMatrix) && ~isempty(M1)
                                original = M1; M1 = @(v) original(leftMatrix\v);
                            end
                            if ~isempty(rightMatrix) && ~isempty(M2)
                                original = M2; M2 = @(v) rightMatrix\original(v);
                            end
                            argumentsCell = {'method',options.krylov,'tol',eta, ...
                                'absoluteTolerance',options.krylovOpts.absoluteTolerance, ...
                                'maxIter',options.krylovOpts.maxIt,'restart',options.krylovOpts.restart, ...
                                'M1',M1,'M2',M2,'maxBytes',options.maxKrylovBytes};
                            if p.side ~= "none"
                                leftAction=[];rightAction=[];
                                if ~isempty(prepared.left)
                                    rawLeft=prepared.left;leftAction=@(v)obj.applyPreconditioner(rawLeft,v,struct(),false);
                                end
                                if ~isempty(prepared.right)
                                    rawRight=prepared.right;
                                    if p.variableRight,rightAction=@(v,inner)obj.applyPreconditioner(rawRight,v,inner,true);
                                    else,rightAction=@(v)obj.applyPreconditioner(rawRight,v,struct(),false);end
                                end
                                argumentsCell = [argumentsCell,{'left',leftAction,'right',rightAction, ...
                                    'variableRight',p.variableRight}]; %#ok<AGROW>
                            end
                            [delta,linear]=obj.computeDirection(linearSolver,workOperator,rhs,argumentsCell);
                            if ~isfloat(delta)||~isequal(size(delta),size(rhs))||~strcmp(class(delta),class(rhs))||~allfinite(delta)
                                error('mdemat:optimize:DirectionShape','A direction stage must return a finite matching working column.');
                            end
                            detail=[];
                            if isfield(linear,'operatorApplications')
                                detail=linear.rhsReports(1);
                                stats.operatorApplications=stats.operatorApplications+linear.operatorApplications;
                                stats.preconditionerApplications=stats.preconditionerApplications+linear.preconditionerApplications;
                                stats.innerIterations=stats.innerIterations+linear.totalIterations;
                                if isnan(stats.innerIterations),stats.innerIterationCountKind='unavailable-native-total';end
                            else
                                stats.directLinearReport=linear;
                                if ~linear.converged,reason="linearFailure";break;end
                            end
                        step = applyRightMap(delta);
                        if ~allfinite(step), reason = "nonfiniteTrial"; break; end
                        % This is the original physical row-scaled forcing certificate,
                        % independent of any extra left inverse/equilibration. Keep it
                        % scaled during arithmetic; unscaled directional Jv may overflow.
                        scaledLinear = scaledModelAction(step)+rootScaled(F,options.residualScale);
                        logLinear = rootLogNorm(scaledLinear,ones(n,1));
                        threshold = max(log(options.forcing.absoluteTolerance),log(eta)+logR);
                        forcingPassed = logLinear <= threshold;
                        if eta == 0 && options.forcing.absoluteTolerance == 0
                            forcingPassed = all(scaledLinear == 0);
                        end
                        if ~isempty(detail)
                            workingLinear=scaledLinear;if ~isempty(leftMatrix),workingLinear=leftMatrix*workingLinear;end
                            stats = recordLinear(stats,detail,scaledLinear,workingLinear, ...
                                eta,exp(logLinear-logR),modelSource,empiricalPassed,options.storeHistory,options.residualScale);
                        end
                        if ~forcingPassed
                            reason = "linearFailure"; break;
                        end
                        slope = NaN;
                        if options.lineSearch == "armijo"
                            derivative = armijoDerivative(step);
                            % Normalize both factors by the residual norm before forming
                            % the inner product, so finite norms may exceed realmax.
                            a = normalized(F,options.residualScale,logR);
                            b = normalized(derivative,options.residualScale,logR);
                            slope = real(a'*b);
                            if ~isfinite(slope) || slope >= 0
                                reason = "lineSearchFailure"; break;
                            end
                        end
                        [candidate,candidateF,accepted,failure,trials] = obj.searchTrial( ...
                            @evaluate,x,F,step,options,logR,slope);
                        stats.lineSearchTrials = stats.lineSearchTrials+trials;
                        if ~accepted, reason = failure; break; end
                        if ~isfloat(candidate)||~isequal(size(candidate),size(x))||~strcmp(class(candidate),class(x))||~allfinite(candidate)|| ...
                                ~isfloat(candidateF)||~isequal(size(candidateF),size(F))||~strcmp(class(candidateF),class(F))||~allfinite(candidateF)
                            error('mdemat:optimize:TrialShape','An accepted trial must preserve finite point/residual axes and class.');
                        end
                        actualStep = candidate-x; x = candidate; F = candidateF;
                        stats = rootSample(stats,F,actualStep,options);
                        stats.functionEvaluations=functionCalls;stats.jacobianEvaluations=jacobianCalls;
                        stats.jacobianRefreshes=jacobianRefreshes;stats.jvEvaluations=jvCalls;
                        obj.commitAccepted(x,F,stats);obj.afterAccepted(x,F,stats);

                        nextLogR = rootLogNorm(F,options.residualScale);
                        if rootConverged(F,nextLogR,initialLogR,options), reason = "converged"; break; end
                        if stalled(actualStep,x,options), reason = "stagnation"; break; end
                        if nextLogR > logR+log(options.divergenceFactor), growing = growing+1; else, growing = 0; end
                        if growing >= options.divergenceIterations, reason = "divergence"; break; end
                        previousLogR = logR; logR = nextLogR; etaPrevious = eta;
                    catch failure
                        if strcmp(failure.identifier,'mdemat:optimize:DifferenceAccuracyLimit')
                            reason = "differenceAccuracyLimit"; break;
                        end
                        rethrow(failure);
                    end
                end
            end
            stats.functionEvaluations = functionCalls;
            stats.jacobianEvaluations = jacobianCalls;
            stats.jacobianRefreshes = jacobianRefreshes;
            stats.jvEvaluations = jvCalls;
            stats.empiricalJvCheckPassed = empiricalPassed;
            stats.differenceSchemesUsed = schemesUsed;
            stats.derivativeCertificate = char(modelSource);
            stats = rootFinish(stats,reason);

                function value = evaluate(point)
                    functionCalls = functionCalls+1;
                    value = residual(point);
                    if ~isfloat(value) || ~isequal(size(value),size(point))
                        error('mdemat:optimize:ResidualShape','F must return a matching floating column.');
                    end
                    if ~strcmp(class(value),class(point))
                        error('mdemat:optimize:NumericClass','F must preserve the input floating class.');
                    end
                    rootDomain(point,value,options.derivativeDomain);
                end
                function matrix = obtainJacobian(point,base)
                    jacobianRefreshes = jacobianRefreshes+1;
                    if isempty(options.jacobian),jacobianCalls=jacobianCalls+1;end
                    matrix=obj.linearize(point,base,options,@differenceJacobian);
                    if ~isfloat(matrix) || ~isequal(size(matrix),[n,n]) || ~allfinite(matrix)
                        error('mdemat:optimize:Jacobian','Jacobian must be a finite matching floating square matrix.');
                    end
                    if ~strcmp(class(matrix),class(x))
                        error('mdemat:optimize:NumericClass','Jacobian must preserve the input floating class.');
                    end
                    rootDomain(point,matrix,options.derivativeDomain);
                    if matrixBytes(matrix) > options.maxJacobianBytes
                        error('mdemat:optimize:JacobianBudget','Visible Jacobian storage exceeds maxJacobianBytes.');
                    end
                end
                function matrix = jacobianAccess(point)
                    if nargin == 0, point = x; end
                    if explicit && isequal(point,jacobianPoint)
                        matrix = J;
                    elseif isequal(point,x)
                        matrix = obtainJacobian(point,F);
                    else
                        matrix = obtainJacobian(point,evaluate(point));
                    end
                end
                function matrix = setupJacobian(point,base,matrix,useMatrix,varargin)
                    target = point;
                    if ~isempty(varargin)
                        if numel(varargin) ~= 1
                            error('mdemat:optimize:Callback','The Jacobian accessor accepts zero or one physical point.');
                        end
                        target = varargin{1};
                    end
                    if useMatrix && isequal(target,point), return; end
                    if isequal(target,point), matrix = obtainJacobian(point,base);
                    else, matrix = obtainJacobian(target,evaluate(target)); end
                end
                function value = boundAction(v,point,base,matrix,useMatrix)
                    jvCalls = jvCalls+1;
                    value=obj.jacobianAction(v,point,base,matrix,useMatrix,options,@differenceAction,1);
                    if ~isfloat(value)||~isequal(size(value),size(v))||~strcmp(class(value),class(v))||~allfinite(value)
                        error('mdemat:optimize:JvShape','A physical derivative action must preserve finite column axes/class.');
                    end
                    rootDomain(v,value,options.derivativeDomain);
                end
                function value = workingAction(v)
                    value=scaledModelAction(applyRightMap(v));
                    if ~isempty(leftMatrix),value=leftMatrix*value;end
                end
                function value=scaledModelAction(v)
                    jvCalls=jvCalls+1;
                    if explicit
                        % The cached model already safely applies Df^-1*J*Dx.
                        value=physicalScaledMatrix*rootScaled(v,options.variableScale);
                    else
                        value=obj.jacobianAction(v,x,F,J,false,options,@differenceAction,options.residualScale);
                    end
                    if ~isfloat(value)||~isequal(size(value),size(v))||~strcmp(class(value),class(v))||~allfinite(value)
                        error('mdemat:optimize:JvShape','The scaled derivative must preserve finite working column axes/class.');
                    end
                    rootDomain(v,value,options.derivativeDomain);
                end
                function value = applyLeftMap(v)
                    value = fixedLeft(v,options.residualScale,leftMatrix);
                end
                function value = applyRightMap(v)
                    value = fixedRight(v,options.variableScale,rightMatrix);
                end
                function matrix = scaleJacobian(matrix)
                    denominator = cast(options.residualScale,class(x));
                    numerator = cast(options.variableScale,class(x));
                    if any(~isfinite(denominator) | denominator <= 0) || ...
                            any(~isfinite(numerator) | numerator <= 0)
                        error('mdemat:optimize:ScalingRange','A required scale is outside the working floating range.');
                    end
                    if all(denominator == 1) && all(numerator == 1), return; end
                    if issparse(matrix)
                        % Work on stored entries, never a dense product of row/column
                        % scales. Binary exponents prevent an intermediate overflow or
                        % underflow from destroying a representable final coefficient.
                        [rows,columns,values] = find(matrix);
                        realValues = binaryScale(real(values),denominator(rows),numerator(columns));
                        if isreal(matrix)
                            values = realValues;
                        else
                            values = complex(realValues, ...
                                binaryScale(imag(values),denominator(rows),numerator(columns)));
                        end
                        matrix = sparse(rows,columns,values,n,n);
                    else
                        realValues = denseScale(real(matrix),denominator,numerator);
                        if isreal(matrix)
                            matrix = realValues;
                        else
                            matrix = complex(realValues,denseScale(imag(matrix),denominator,numerator));
                        end
                    end
                end
                function inverse = legacyInverse(raw)
                    inverse = [];
                    if isempty(raw), return; end
                    if isa(raw,'function_handle') && isscalar(raw)
                        point = x;
                        inverse = @(v) raw(v,@jacobianAccess,point,options.krylovOpts.userData);
                    elseif isnumeric(raw) && isfloat(raw) && isequal(size(raw),[n,n]) && allfinite(raw)
                        inverse = @(v) raw\v;
                    else
                        error('mdemat:optimize:Preconditioner','Legacy preconditioners must be finite matrices or inverse callbacks.');
                    end
                end
                function value = armijoDerivative(v)
                    if ~isempty(options.jvFun)
                        jvCalls = jvCalls+1;
                        value = options.jvFun(v,x,F);
                    elseif currentMatrix && (~isempty(options.jacFun) || ~isempty(options.jacobian))
                        jvCalls = jvCalls+1; value = J*v;
                    else
                        error('mdemat:optimize:UnsupportedArmijoSlope', ...
                            'Armijo requires a user current Jacobian/Jv, not a finite-difference or lagged slope.');
                    end
                    if ~isfloat(value) || ~isequal(size(value),size(v)) || ~strcmp(class(value),class(v)) || ~allfinite(value)
                        error('mdemat:optimize:JvShape','The Armijo derivative action must return a finite matching column.');
                    end
                end
                function matrix = differenceJacobian(point,base)
                    entryBytes = 8;
                    if isa(point,'single'), entryBytes = 4; end
                    entryBytes = 2*entryBytes; % Allow complex callback values without an unbudgeted promotion.
                    scratch = double(n)*(5*entryBytes+16);
                    if options.mType == "dense"
                        required = double(n)*double(n)*entryBytes+scratch;
                        if required > options.maxJacobianBytes
                            error('mdemat:optimize:JacobianBudget','Dense Jacobian allocation exceeds maxJacobianBytes.');
                        end
                        matrix = zeros(n,n,'like',base);
                        for column = 1:n
                            direction = zeros(n,1,'like',point); direction(column) = 1;
                            jvCalls = jvCalls+1;
                            matrix(:,column) = differenceAction(direction,point,base,true);
                        end
                    else
                        % Sparse columns are retained as actual nonzero triplets. Scratch
                        % and both concatenated/staged copies are included in the check.
                        if scratch+24*double(n) > options.maxJacobianBytes
                            error('mdemat:optimize:JacobianBudget','Sparse Jacobian scratch exceeds maxJacobianBytes.');
                        end
                        rows = cell(n,1); values = cell(n,1); columns = cell(n,1); count = 0;
                        for column = 1:n
                            direction = zeros(n,1,'like',point); direction(column) = 1;
                            jvCalls = jvCalls+1;
                            derivative = differenceAction(direction,point,base,true);
                            active = find(derivative ~= 0);
                            count = count+numel(active);
                            required = scratch+24*double(n)+2*double(count)*(entryBytes+16)+8*(n+1);
                            if required > options.maxJacobianBytes
                                error('mdemat:optimize:JacobianBudget','Sparse Jacobian triplets exceed maxJacobianBytes.');
                            end
                            rows{column} = active; values{column} = derivative(active);
                            columns{column} = repmat(column,numel(active),1);
                        end
                        matrix = sparse(vertcat(rows{:}),vertcat(columns{:}),vertcat(values{:}),n,n);
                    end
                end
                function value = differenceAction(v,point,base,forJacobian,outputScale)
                    if nargin < 4, forJacobian = false; end
                    if nargin < 5,outputScale=1;end
                    comparisonScale=options.residualScale./outputScale;
                    scaledOutput=any(outputScale~=1);
                    if scaledOutput,base=rootScaled(base,outputScale);end
                    scheme = options.differenceScheme;
                    if scheme == "auto"
                        scheme = "central";
                        if eta < sqrt(double(eps(class(point)))), scheme = "central4"; end
                    end
                    central = ~forJacobian && ismember(scheme,["central","central4"]) && isempty(options.epsilon);
                    fourthOrder = central && scheme == "central4";
                    if ~any(v), value = zeros(size(v),'like',v); return; end
                    used = "forward";
                    if central, used = scheme; end
                    if ~any(schemesUsed == used), schemesUsed(end+1) = used; end % At most three labels.
                    if ~isempty(options.epsilon)
                        h = options.epsilon; direction = v; magnitude = 1;
                        perturbed = point+cast(h,'like',point)*direction;
                        if ~allfinite(perturbed) || isequal(perturbed,point)
                            error('mdemat:optimize:UnrepresentablePerturbation','epsilon*v gives no finite representable perturbation.');
                        end
                    else
                        scaledDirection = rootScaled(v,options.variableScale);
                        magnitude = max([abs(real(scaledDirection));abs(imag(scaledDirection))]);
                        direction = v/magnitude;
                        scaledPoint = rootScaled(point,options.variableScale);
                        normalizedDirection = rootScaled(direction,options.variableScale);
                        if forJacobian
                            % A coordinate column must not inherit the units or size
                            % of an unrelated point coordinate. Directional Jv keeps
                            % its whole-vector step heuristic.
                            active = v ~= 0;
                            pointMagnitude = max([abs(real(scaledPoint(active))); ...
                                abs(imag(scaledPoint(active)));1]);
                        else
                            pointMagnitude = max([abs(real(scaledPoint));abs(imag(scaledPoint));1]);
                        end
                        power = .5;
                        if central, power = 1/3; end
                        if fourthOrder, power = 1/5; end
                        h = double(eps(class(point)))^power*double(pointMagnitude)/max(1,double(norm(normalizedDirection)));
                        % Keep the heuristic magnitude within sqrt(2), but use a dyadic
                        % step so binary linear states need not inherit a division tail.
                        % Explicit epsilon above retains its original absolute value.
                        h = pow2(round(log2(h)));
                        for adjustment = 1:8
                            perturbed = point+cast(h,'like',point)*direction;
                            if allfinite(perturbed) && ~isequal(perturbed,point), break; end
                            h = 2*h;
                        end
                        if ~allfinite(perturbed) || isequal(perturbed,point)
                            error('mdemat:optimize:UnrepresentablePerturbation','No finite representable directional perturbation was found.');
                        end
                    end
                    visited = [];
                    for refinement = 0:options.maxDifferenceRefinements
                        if ~isfinite(h) || h <= 0 || any(visited == h)
                            error('mdemat:optimize:DifferenceAccuracyLimit','Directional step refinement exhausted its finite budget.');
                        end
                        visited(end+1) = h; %#ok<AGROW>
                        coarse = differenceAt(h);
                        if options.differenceCheck == "stephalving"
                            fine = differenceAt(h/2);
                            logValue = max(rootLogNorm(coarse,comparisonScale),rootLogNorm(fine,comparisonScale));
                            logThreshold = logAdd(log(options.differenceAbsoluteTolerance),log(options.differenceRelativeTolerance)+logValue);
                            discrepancy = rootLogNorm(fine-coarse,comparisonScale);
                            noise = noiseBound(h/2);
                            if discrepancy <= logThreshold && noise <= logThreshold
                                value = fine; empiricalPassed = true; return;
                            end
                            if noise > logThreshold, h = 2*h; else, h = h/2; end
                        else
                            value = coarse;
                            if options.residualNoise == 0, return; end
                            logThreshold = logAdd(log(options.differenceAbsoluteTolerance), ...
                                log(options.differenceRelativeTolerance)+rootLogNorm(value,comparisonScale));
                            if noiseBound(h) <= logThreshold, return; end
                            h = 2*h;
                        end
                    end
                    error('mdemat:optimize:DifferenceAccuracyLimit','The directional difference did not satisfy its declared accuracy budget.');

                    function derivative = differenceAt(stepLength)
                        trial = point+cast(stepLength,'like',point)*direction;
                        if ~allfinite(trial) || isequal(trial,point)
                            error('mdemat:optimize:UnrepresentablePerturbation','A directional refinement is not representable.');
                        end
                        trialF = evaluate(trial);if scaledOutput,trialF=rootScaled(trialF,outputScale);end
                        if central
                            opposite = point-cast(stepLength,'like',point)*direction;
                            if ~allfinite(opposite) || isequal(opposite,point)
                                error('mdemat:optimize:UnrepresentablePerturbation','The opposite central perturbation is not representable.');
                            end
                            oppositeF = evaluate(opposite);if scaledOutput,oppositeF=rootScaled(oppositeF,outputScale);end
                            derivative = (trialF-oppositeF)/cast(2*stepLength,'like',point);
                            if fourthOrder
                                farther = point+cast(2*stepLength,'like',point)*direction;
                                nearer = point-cast(2*stepLength,'like',point)*direction;
                                if ~allfinite(farther) || ~allfinite(nearer) || isequal(farther,point) || isequal(nearer,point)
                                    error('mdemat:optimize:UnrepresentablePerturbation','A fourth-order central perturbation is not representable.');
                                end
                                farF=evaluate(farther);nearF=evaluate(nearer);
                                if scaledOutput,farF=rootScaled(farF,outputScale);nearF=rootScaled(nearF,outputScale);end
                                farDifference = (farF-nearF)/cast(4*stepLength,'like',point);
                                derivative = derivative+(derivative-farDifference)/3;
                            end
                            derivative = derivative*cast(magnitude,'like',point);
                        else
                            derivative = ((trialF-base)/cast(stepLength,'like',point))*cast(magnitude,'like',point);
                        end
                        if ~allfinite(derivative)
                            error('mdemat:optimize:DifferenceAccuracyLimit','The directional difference left the floating working range.');
                        end
                    end
                    function value = noiseBound(stepLength)
                        value = -Inf;
                        if options.residualNoise ~= 0
                            value = log(2)+log(options.residualNoise)-log(min(options.residualScale))+ ...
                                log(double(magnitude))-log(stepLength);
                        end
                    end
                end
        end
    end
    methods (Access=private)
        function assertIdle(obj)
            if obj.Running,error('mdemat:optimize:ReentrantSolve','One root solver cannot overlap or reset active solves.');end
        end
        function endRun(obj),obj.Running=false;end
        function clearRun(obj)
            obj.Solution=[];obj.Residual=[];obj.Report=struct();obj.Status="READY";
        end
        function commitAccepted(obj,x,F,stats)
            obj.Solution=x;obj.Residual=F;obj.Report=stats;
        end
    end
end

function value = refreshJacobian(iteration,policy,empty)
value = empty;
if isstring(policy)
    value = value || policy == "everyiteration";
else
    value = value || mod(iteration-1,policy) == 0;
end
end

function order = permutation(matrix,method)
order = 1:size(matrix,1);
if method == "none", return; end
switch method
    case "dissect", order = dissect(sparse(matrix));
    case "amd", order = amd(sparse(matrix));
    case "colamd", order = colamd(sparse(matrix));
    case "symrcm", order = symrcm(sparse(matrix));
end
end

function bytes = matrixBytes(matrix)
entry = 8;
if isa(matrix,'single'), entry = 4; end
if ~isreal(matrix), entry = 2*entry; end
if issparse(matrix)
    % CSC capacity, including caller-reserved empty slots, is retained
    % storage even when only a few of those slots are mathematically nonzero.
    bytes = double(nzmax(matrix))*(entry+8)+8*(size(matrix,2)+1);
else
    bytes = double(numel(matrix))*entry;
end
end

function result = denseScale(values,denominator,numerator)
% Keep the ordinary two-operation path; repair only unsafe associations.
intermediate = values./denominator;
unsafe = values ~= 0 & abs(intermediate) < realmin(class(values));
result = intermediate.*numerator.';
unsafe = unsafe | ~isfinite(result) | (values ~= 0 & result == 0);
if any(unsafe,'all')
    [rows,columns] = find(unsafe);
    result(unsafe) = binaryScale(values(unsafe),denominator(rows),numerator(columns));
end
end

function result = binaryScale(values,denominator,numerator)
% Scale real components separately: a finite complex value may have very
% different real/imaginary scales. Mantissas remain bounded throughout.
[fraction,exponent] = log2(abs(values));
[denominatorFraction,denominatorExponent] = log2(denominator);
[numeratorFraction,numeratorExponent] = log2(numerator);
fraction = sign(values).*((fraction.*numeratorFraction)./denominatorFraction);
exponent = exponent+numeratorExponent-denominatorExponent;
exponent(values == 0) = 0;
result = pow2(fraction,exponent);
if any(~isfinite(result)) || any(values ~= 0 & result == 0)
    error('mdemat:optimize:ScalingRange','A final scaled Jacobian component is outside the working floating range.');
end
end

function eta = forcingValue(iteration,current,previous,old,forcing)
eta = forcing.eta;
if forcing.mode == "eisenstatwalker2"
    eta = forcing.eta0;
    if iteration > 1
        raw = log(forcing.gamma)+forcing.alpha*(current-previous);
        safeguard = log(forcing.gamma)+forcing.alpha*log(old);
        if safeguard > log(forcing.theta), raw = max(raw,safeguard); end
        eta = exp(min(log(forcing.etaMax),max(log(forcing.etaMin),raw)));
    end
end
end

function validateSides(prepared,policy,n,workClass)
left = ~isempty(prepared.left); right = ~isempty(prepared.right);
valid = (policy.side == "none" && ~left && ~right) || ...
    (policy.side == "left" && left && ~right) || ...
    (policy.side == "right" && ~left && right) || ...
    (policy.side == "split" && left && right);
if ~valid, error('mdemat:optimize:PreconditionerSide','Prepared inverse actions must match the declared side.'); end
for side={'left','right'}
    raw=prepared.(side{1});
    valid=isempty(raw)||isa(raw,'decomposition')||isa(raw,'function_handle')&&isscalar(raw)|| ...
        isfloat(raw)&&isequal(size(raw),[n,n])&&strcmp(class(raw),workClass)&&allfinite(raw);
    if ~valid,error('mdemat:linalg:Preconditioner','Inverse matrices must preserve working size and floating class.');end
end
if policy.variableRight && ~isa(prepared.right,'function_handle')
    error('mdemat:optimize:VariablePreconditioner','Variable right inverse actions must be function handles.');
end
end

function result = recordLinear(result,detail,physical,working,eta,ratio,source,empirical,keepHistory,physicalScale)
record = result.krylovStats;
index = 1;
if keepHistory, index = numel(record.exitStatusId)+1; end
record.exitStatusId(index) = detail.flag;
record.linearRes(index) = detail.preconditionedRelativeResidual;
record.trueLinearRes(index) = detail.relativeResidual;
record.linearSteps(index) = detail.iterations;
if keepHistory
    record.rawIterations{index} = detail.rawIterations;
    record.resVec{index} = detail.residualVector;
end
record.physicalLinearResidual(index) = exp(rootLogNorm(physical,physicalScale,"multiply"));
record.workingLinearResidual(index) = exp(rootLogNorm(working,ones(numel(working),1)));
record.preconditionedRelativeResidual(index) = detail.preconditionedRelativeResidual;
record.nativeRelativeResidual(index) = detail.nativeRelativeResidual;
record.nativeResidualDefinition{index} = detail.nativeResidualDefinition;
record.forcingRelativeTolerance(index) = eta;
record.attainedForcingRatio(index) = ratio;
record.linearModelSource{index} = char(source);
record.empiricalJvCheckPassed(index) = empirical;
record.effectiveKrylovTolerance(index) = detail.effectiveKrylovTolerance;
record.residualVectorNormalizationScale(index) = detail.residualVectorNormalizationScale;
result.krylovStats = record;
end

function result = normalized(value,scale,logNorm)
% Unit-normalize by a logarithmic factor without materializing exp(logNorm).
component = max([abs(real(value));abs(imag(value));0]);
if component == 0, result = zeros(size(value),'like',value); return; end
factor = exp(log(double(component))-log(scale)-logNorm);
result = (value/component).*cast(factor,'like',value);
if ~allfinite(result), error('mdemat:optimize:ScalingRange','The normalized merit slope is not representable.'); end
end

function value = stalled(step,point,options)
threshold = logAdd(log(options.xTol),log(options.stepRelativeTolerance)+max(0,rootLogNorm(point,options.variableScale)));
value = all(step == 0) || rootLogNorm(step,options.variableScale) <= threshold;
end

function value = logAdd(a,b)
maximum = max(a,b); value = maximum;
if maximum ~= -Inf, value = maximum+log(exp(a-maximum)+exp(b-maximum)); end
end

function value = fixedLeft(v,scale,matrix)
value = rootScaled(v,scale);
if ~isempty(matrix), value = matrix*value; end
if ~allfinite(value), error('mdemat:optimize:ScalingRange','The left working transformation overflowed.'); end
end

function value = fixedRight(v,scale,matrix)
value = v;
if ~isempty(matrix), value = matrix*value; end
value = rootScaled(value,scale,"multiply");
end
