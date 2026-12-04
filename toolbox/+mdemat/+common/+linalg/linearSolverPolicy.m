function policy=linearSolverPolicy(varargin)
%LINEARSOLVERPOLICY Canonical plain controls, independent of solver objects.
% Matrix and inverse actions are runtime inputs; codecs reject live callbacks.
policy=struct('nnzTh',1e5,'condTh',Inf,'maxIter',1000,'tol',1e-8, ...
    'restart',50,'recordHash',false,'method',"auto",'preconditioner',"legacy", ...
    'absoluteTolerance',0,'luPivotTolerance',[.1,.001], ...
    'M1',[],'M2',[],'left',[],'right',[],'variableRight',false, ...
    'initial',[],'operatorNormBound',[],'maxBytes',268435456);
if numel(varargin)==1&&isstruct(varargin{1})&&isscalar(varargin{1}),patch=varargin{1};
else
    if mod(numel(varargin),2),error('mdemat:linalg:UnknownOption','Use name-value controls or one scalar struct.');end
    patch=struct();
    for k=1:2:numel(varargin)
        name=varargin{k};
        if ~(ischar(name)&&isrow(name)||isstring(name)&&isscalar(name)),error('mdemat:linalg:UnknownOption','Option names must be scalar text.');end
        patch.(char(name))=varargin{k+1};
    end
end
names=fieldnames(patch);
for k=1:numel(names)
    if ~isfield(policy,names{k}),error('mdemat:linalg:UnknownOption','Unknown linear setting %s.',names{k});end
    policy.(names{k})=patch.(names{k});
end
policy.method=lower(string(policy.method));policy.preconditioner=lower(string(policy.preconditioner));
if ~isscalar(policy.method)||~ismember(policy.method,["auto","direct","gmres","pcg","fgmres","bicgstab","minres","symmlq","bicgstabl","cgs","tfqmr"])
    error('mdemat:linalg:Method','Unknown linear method.');
end
if ~isscalar(policy.preconditioner)||~ismember(policy.preconditioner,["legacy","auto","none","ilu","ichol"])
    error('mdemat:linalg:Preconditioner','Unknown preparation strategy.');
end
for name={'nnzTh','condTh'},validateattributes(policy.(name{1}),{'double'},{'real','scalar','positive','nonnan'});end
for name={'maxIter','restart'},validateattributes(policy.(name{1}),{'double'},{'real','finite','scalar','integer','positive'});end
for name={'tol','absoluteTolerance'},validateattributes(policy.(name{1}),{'double'},{'real','finite','scalar','nonnegative'});end
validateattributes(policy.maxBytes,{'double'},{'real','finite','scalar','positive'});
validateattributes(policy.operatorNormBound,{'double'},{'real','finite','nonnegative'});
if ~isempty(policy.operatorNormBound)&&~isscalar(policy.operatorNormBound),error('mdemat:linalg:OperatorNorm','Expected a scalar norm bound.');end
for name={'recordHash','variableRight'}
    if ~islogical(policy.(name{1}))||~isscalar(policy.(name{1})),error('mdemat:linalg:Option','%s must be scalar logical.',name{1});end
end
pivot=policy.luPivotTolerance;
if ~isnumeric(pivot)||~isreal(pivot)||~isvector(pivot)||~ismember(numel(pivot),[1,2])||~allfinite(pivot)||any(pivot<0|pivot>1)
    error('mdemat:linalg:LuPivotTolerance','LU pivot tolerance is a finite scalar or pair in [0,1].');
end
pivot=full(double(pivot(:).'));if isscalar(pivot),pivot=[pivot,.001];end
policy.luPivotTolerance=pivot;
end
