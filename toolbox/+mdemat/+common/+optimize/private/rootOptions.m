function options = rootOptions(algorithm,initial,varargin)
%ROOTOPTIONS Normalize per-call options for the selected mathematical method.
%   Legacy names are accepted only at this boundary. Irrelevant nondefault
%   controls are rejected rather than constructing an unused solver policy.
validateattributes(initial,{'single','double'},{'finite','vector','nonempty'});
n = numel(initial);
options=rootDefaultOptions(initial);
defaults = options;
if isscalar(varargin) && isstruct(varargin{1}) && isscalar(varargin{1})
    options = merge(options,varargin{1});
else
    if mod(numel(varargin),2) ~= 0, error('mdemat:optimize:UnknownOption','Supply name-value options or one scalar struct.'); end
    for index = 1:2:numel(varargin)
        key = varargin{index};
        if ~(ischar(key) || (isstring(key) && isscalar(key))) || ~isfield(options,char(key))
            error('mdemat:optimize:UnknownOption','Unknown nonlinear option.');
        end
        options.(char(key)) = varargin{index+1};
    end
end
% Common stopping, scaling, history and bounded-search controls apply to all
% methods. The method-specific numerical policy is handled after this block.
for key = {'fTol','relativeTolerance','xTol','stepRelativeTolerance'}
    validateattributes(options.(key{1}),{'numeric'},{'real','finite','scalar','nonnegative'});
    options.(key{1}) = double(options.(key{1}));
end
validateattributes(options.maxIter,{'numeric'},{'real','finite','scalar','integer','nonnegative'});
validateattributes(options.divergenceFactor,{'numeric'},{'real','scalar','>',1});
validateattributes(options.divergenceIterations,{'numeric'},{'real','finite','scalar','integer','positive'});
for key = {'maxIter','divergenceFactor','divergenceIterations'}
    options.(key{1}) = double(options.(key{1}));
end
if ~islogical(options.storeHistory) || ~isscalar(options.storeHistory)
    error('mdemat:optimize:Option','storeHistory must be a scalar logical.');
end
options.variableScale = scale(options.variableScale,n,'variableScale');
options.residualScale = scale(options.residualScale,n,'residualScale');
options.lineSearch = lower(string(options.lineSearch));
if ~isscalar(options.lineSearch), error('mdemat:optimize:Option','Selectors must be scalar strings.'); end
mustBeMember(options.lineSearch,["none","backtracking","armijo"]);
search = struct('minStep',1e-8,'contractionRate',.5,'maxSteps',40,'sufficientDecrease',1e-4);
if options.lineSearch == "none", requireDefaults(options.lineSearchOpts,search,'lineSearch="none"','lineSearchOpts'); end
s = merge(search,options.lineSearchOpts);
validateattributes(s.minStep,{'numeric'},{'real','finite','scalar','>=',0,'<=',1});
validateattributes(s.maxSteps,{'numeric'},{'real','finite','scalar','integer','positive'});
for key = {'contractionRate','sufficientDecrease'}
    validateattributes(s.(key{1}),{'numeric'},{'real','finite','scalar','>',0,'<',1});
end
keys = fieldnames(s);
for index = 1:numel(keys), s.(keys{index}) = double(s.(keys{index})); end
options.lineSearchOpts = s;

if algorithm=="fixedPoint"
    options=fixedPointControls(options,defaults,n,initial);
    return;
end
[krylov,forcing,preconditioner]=policyDefaults(n,initial);
requireDefaults(options,defaults,algorithm,'',{'relaxation'});
options.derivativeDomain=lower(string(options.derivativeDomain));
if ~isscalar(options.derivativeDomain)||~ismember(options.derivativeDomain,["auto","real","realified","complexlinear"])
    error('mdemat:optimize:DerivativeDomain','Declare real, realified or complexLinear derivatives.');
end

if algorithm == "newton"
    requireDefaults(options,defaults,algorithm,'',{'krylov','maxKrylovBytes'});
    requireDefaults(options.preconditioner,preconditioner,algorithm,'preconditioner');
end
for key = {'differenceRelativeTolerance','differenceAbsoluteTolerance','residualNoise'}
    validateattributes(options.(key{1}),{'numeric'},{'real','finite','scalar','nonnegative'});
    options.(key{1}) = double(options.(key{1}));
end
for key = {'maxJacobianBytes','maxKrylovBytes'}
    validateattributes(options.(key{1}),{'numeric'},{'real','finite','scalar','positive'});
end
validateattributes(options.damping,{'numeric'},{'real','finite','scalar','positive','<=',1});
validateattributes(options.maxDifferenceRefinements,{'numeric'},{'real','finite','scalar','integer','nonnegative'});
for key = {'damping','maxJacobianBytes','maxKrylovBytes','maxDifferenceRefinements'}
    options.(key{1}) = double(options.(key{1}));
end
for key = {'useMatrix','equilibrate'}
    if ~islogical(options.(key{1})) || ~isscalar(options.(key{1}))
        error('mdemat:optimize:Option','%s must be a scalar logical.',key{1});
    end
end
for key = {'jacFun','jvFun'}
    value = options.(key{1});
    if ~isempty(value) && ~(isa(value,'function_handle') && isscalar(value))
        error('mdemat:optimize:Callback','%s must be empty or a scalar function handle.',key{1});
    end
end
if ~isempty(options.jacFun) && ~isempty(options.jacobian)
    error('mdemat:optimize:JacobianConflict','jacFun and jacobian are mutually exclusive.');
end
for key = {'mType','krylov','reorderingMethod','differenceCheck','differenceScheme'}
    options.(key{1}) = lower(string(options.(key{1})));
    if ~isscalar(options.(key{1})), error('mdemat:optimize:Option','Selectors must be scalar strings.'); end
end
mustBeMember(options.mType,["sparse","dense"]);
mustBeMember(options.krylov,["gmres","bicgstab","pcg","minres","symmlq","bicgstabl","cgs","tfqmr","fgmres"]);
mustBeMember(options.reorderingMethod,["dissect","amd","colamd","symrcm","none"]);
mustBeMember(options.differenceCheck,["none","stephalving"]);
mustBeMember(options.differenceScheme,["auto","forward","central","central4"]);
if ~isempty(options.epsilon)
    validateattributes(options.epsilon,{'numeric'},{'real','finite','scalar','positive'});
    options.epsilon = double(options.epsilon);
end
patch = krylovPatch(options.krylovOpts);
if algorithm == "newton"
    requireDefaults(patch,krylov,algorithm,'krylovOpts',{'maxIt','restart','M1','M2','userData'});
end
k = merge(krylov,patch);
validateattributes(k.tol,{'numeric'},{'real','finite','scalar','>=',0,'<',1});
validateattributes(k.absoluteTolerance,{'numeric'},{'real','finite','scalar','nonnegative'});
for key = {'maxIt','restart'}, validateattributes(k.(key{1}),{'numeric'},{'real','finite','scalar','integer','positive'}); end
for key = {'tol','absoluteTolerance','maxIt','restart'}, k.(key{1}) = double(k.(key{1})); end
options.krylovOpts = k;
f = merge(forcing,options.forcing); f.mode = lower(string(f.mode));
mustBeMember(f.mode,["fixed","eisenstatwalker2"]);
if isempty(f.eta), f.eta = k.tol; end
validateattributes(f.eta,{'numeric'},{'real','finite','scalar','>=',0,'<',1});
validateattributes(f.absoluteTolerance,{'numeric'},{'real','finite','scalar','nonnegative'});
validateattributes(f.gamma,{'numeric'},{'real','finite','scalar','>',0,'<=',1});
validateattributes(f.alpha,{'numeric'},{'real','finite','scalar','>',1,'<=',2});
validateattributes(f.theta,{'numeric'},{'real','finite','scalar','>=',0,'<',1});
if ~(isscalar(f.etaMin) && isscalar(f.eta0) && isscalar(f.etaMax) && ...
        all(isfinite([f.etaMin,f.eta0,f.etaMax])) && 0 <= f.etaMin && ...
        f.etaMin <= f.eta0 && f.eta0 <= f.etaMax && f.etaMax < 1)
    error('mdemat:optimize:Forcing','Require 0<=etaMin<=eta0<=etaMax<1.');
end
for key = {'eta','absoluteTolerance','eta0','gamma','alpha','theta','etaMin','etaMax'}
    f.(key{1}) = double(f.(key{1}));
end
options.forcing = f;
if isnumeric(options.jacobianUpdate)
    validateattributes(options.jacobianUpdate,{'numeric'},{'real','finite','scalar','integer','positive'});
    options.jacobianUpdate = double(options.jacobianUpdate);
else
    options.jacobianUpdate = lower(string(options.jacobianUpdate));
    mustBeMember(options.jacobianUpdate,["everyiteration","frozen"]);
end
if algorithm ~= "newton" && ~(isstring(options.jacobianUpdate) && options.jacobianUpdate == "everyiteration")
    error('mdemat:optimize:JacobianUpdate','Only solveNewton supports a lagged Jacobian.');
end
if options.equilibrate, options.useMatrix = true; end
p = merge(preconditioner,options.preconditioner);
p.side = lower(string(p.side)); p.update = lower(string(p.update));
mustBeMember(p.side,["none","left","right","split"]);
mustBeMember(p.update,["once","everyouter","interval"]);
validateattributes(p.updateEvery,{'numeric'},{'real','finite','scalar','integer','positive'});
if ~islogical(p.variableRight) || ~isscalar(p.variableRight)
    error('mdemat:optimize:Preconditioner','variableRight must be a scalar logical.');
end
if ~isempty(p.setup) && ~(isa(p.setup,'function_handle') && isscalar(p.setup))
    error('mdemat:optimize:Callback','setup must be a scalar function handle.');
end
newPreconditioner = p.side ~= "none" || ~isempty(p.setup) || ~isempty(p.left) || ~isempty(p.right) || p.variableRight;
legacy = ~isempty(k.M1) || ~isempty(k.M2);
if newPreconditioner && legacy
    error('mdemat:optimize:PreconditionerConflict','New side records and legacy M1/M2 cannot be combined.');
end
if legacy && (any(options.variableScale ~= 1) || any(options.residualScale ~= 1))
    error('mdemat:optimize:PreconditionerCoordinates','Nonunit scaling with legacy preconditioners requires an explicit side record.');
end
if p.variableRight && options.krylov ~= "fgmres"
    error('mdemat:optimize:VariablePreconditioner','Variable right preconditioning requires krylov="fgmres".');
end
if p.side == "none" && newPreconditioner
    error('mdemat:optimize:Preconditioner','Declare the side of every new preconditioner.');
end
if algorithm == "preconditionedNewtonKrylov" && ~(newPreconditioner || legacy)
    error('mdemat:optimize:MissingPreconditioner','The preconditioned entry requires an inverse action or setup record.');
end
p.updateEvery = double(p.updateEvery);
options.preconditioner = p;
end

function result = merge(base,patch)
if ~isstruct(patch) || ~isscalar(patch)
    error('mdemat:optimize:Option','Nested options must be scalar structs.');
end
result = base;
keys = fieldnames(patch);
for index = 1:numel(keys)
    if ~isfield(base,keys{index}), error('mdemat:optimize:UnknownOption','Unknown option "%s".',keys{index}); end
    result.(keys{index}) = patch.(keys{index});
end
end

function patch = krylovPatch(patch)
if ~isstruct(patch) || ~isscalar(patch)
    error('mdemat:optimize:Option','Nested options must be scalar structs.');
end
if ~isfield(patch,'maxIter'), return; end
alias = patch.maxIter;
patch = rmfield(patch,'maxIter');
if isempty(alias), return; end
validateattributes(alias,{'numeric'},{'real','finite','scalar','integer','positive'});
if isfield(patch,'maxIt') && ~isempty(patch.maxIt)
    validateattributes(patch.maxIt,{'numeric'},{'real','finite','scalar','integer','positive'});
    if double(alias) ~= double(patch.maxIt)
        error('mdemat:optimize:KrylovIterationConflict','maxIt and maxIter specify different linear iteration limits.');
    end
end
patch.maxIt = alias;
end

function requireDefaults(patch,defaults,algorithm,group,names)
if ~isstruct(patch) || ~isscalar(patch)
    error('mdemat:optimize:Option','Nested options must be scalar structs.');
end
if nargin < 5, names = fieldnames(patch); end
for index = 1:numel(names)
    name = names{index};
    if ~isfield(patch,name), continue; end
    if ~isfield(defaults,name), error('mdemat:optimize:UnknownOption','Unknown option "%s".',name); end
    a = patch.(name); b = defaults.(name);
    same = isequaln(a,b);
    if (ischar(a) || (isstring(a) && isscalar(a))) && ...
            (ischar(b) || (isstring(b) && isscalar(b)))
        same = strcmpi(string(a),string(b));
    end
    if ~same
        if ~isempty(group), name = [group,'.',name]; end
        error('mdemat:optimize:OptionNotApplicable','%s does not use nondefault option %s.',algorithm,name);
    end
end
end

function value = scale(value,n,name)
validateattributes(value,{'numeric'},{'real','finite','vector','positive'});
if isscalar(value), value = repmat(double(value),n,1); else, value = double(value(:)); end
if numel(value) ~= n, error('mdemat:optimize:ScaleShape','%s must be scalar or match x.',name); end
end

function options=fixedPointControls(options,defaults,n,initial)
% Fixed-point controls have no Jacobian, Krylov or preconditioner execution.
algorithm="fixedPoint";
[krylov,forcing,preconditioner]=policyDefaults(n,initial);
    if options.lineSearch == "armijo"
        error('mdemat:optimize:UnsupportedArmijoSlope','Fixed-point iteration has no Newton derivative slope.');
    end
    inactive = {'damping','useMatrix','epsilon','mType','jacFun','jacobian','jvFun', ...
        'jacobianUpdate','krylov','equilibrate','reorderingMethod','maxJacobianBytes', ...
        'maxKrylovBytes','derivativeDomain','differenceCheck','differenceScheme','differenceRelativeTolerance', ...
        'differenceAbsoluteTolerance','residualNoise','maxDifferenceRefinements'};
    requireDefaults(options,defaults,algorithm,'',inactive);
    requireDefaults(krylovPatch(options.krylovOpts),krylov,algorithm,'krylovOpts');
    resolvedForcing = forcing; resolvedForcing.eta = krylov.tol;
    forcingPatch = options.forcing;
    if isstruct(forcingPatch) && isscalar(forcingPatch) && isfield(forcingPatch,'eta') && isempty(forcingPatch.eta)
        forcingPatch = rmfield(forcingPatch,'eta');
    end
    requireDefaults(forcingPatch,resolvedForcing,algorithm,'forcing');
    requireDefaults(options.preconditioner,preconditioner,algorithm,'preconditioner');
    validateattributes(options.relaxation,{'numeric'},{'real','finite','scalar','positive'});
    options.relaxation = double(options.relaxation);
    % Preserve the public diagnostic metadata without validating/building an
    % unused Jacobian, Krylov or preconditioner policy for this iteration.
    options.forcing = resolvedForcing;
end

function [krylov,forcing,preconditioner]=policyDefaults(n,initial)
% Plain compatibility defaults, shared only to validate the public vocabulary.
krylov = struct('tol',1e-4,'maxIt',max(2*n,40),'restart',min(30,n), ...
    'M1',[],'M2',[],'userData',struct(),'absoluteTolerance',0);
forcing = struct('mode',"fixed",'eta',[],'absoluteTolerance',0,'eta0',.1, ...
    'gamma',.9,'alpha',1.5,'theta',.1,'etaMin',sqrt(double(eps(class(initial)))),'etaMax',.9);
preconditioner = struct('side',"none",'left',[],'right',[],'setup',[],'update',"everyOuter", ...
    'updateEvery',1,'variableRight',false);
end
