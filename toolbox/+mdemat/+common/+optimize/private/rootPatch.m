function [patch,linear]=rootPatch(varargin)
%ROOTPATCH Parse immutable caller controls; size checks occur at solve.
linear=[];patch=struct();
if numel(varargin)==1&&isstruct(varargin{1})&&isscalar(varargin{1}),patch=varargin{1};
else
    if mod(numel(varargin),2),error('mdemat:optimize:UnknownOption','Supply name-value controls or one scalar struct.');end
    for k=1:2:numel(varargin)
        name=varargin{k};
        if ~(ischar(name)&&isrow(name)||isstring(name)&&isscalar(name)),error('mdemat:optimize:UnknownOption','Invalid option name.');end
        patch.(char(name))=varargin{k+1};
    end
end
if isfield(patch,'linearSolver'),linear=patch.linearSolver;patch=rmfield(patch,'linearSolver');end
for name={'fTol','relativeTolerance','xTol','stepRelativeTolerance'}
    if isfield(patch,name{1}),validateattributes(patch.(name{1}),{'numeric'},{'real','finite','scalar','nonnegative'});end
end
if isfield(patch,'maxIter'),validateattributes(patch.maxIter,{'numeric'},{'real','finite','scalar','integer','nonnegative'});end
for name={'jacFun','jvFun'}
    if isfield(patch,name{1})&&~isempty(patch.(name{1}))&&~(isa(patch.(name{1}),'function_handle')&&isscalar(patch.(name{1})))
        error('mdemat:optimize:Callback','Jacobian callbacks must be scalar function handles.');
    end
end
if isfield(patch,'jacobian')&&~isempty(patch.jacobian)
    validateattributes(patch.jacobian,{'single','double'},{'2d','square','finite'});
end
prototype=rootDefaultOptions(0);
if ~all(ismember(fieldnames(patch),fieldnames(prototype))),error('mdemat:optimize:UnknownOption','Unknown nonlinear control.');end
end
