function V = applyStencil(stencil,U,options)
%APPLYSTENCIL Apply local weights; transpose/adjoint scatter into source rows.
%   backend="auto" uses the optional compiled kernel when supported. "matlab"
%   selects the portable reference implementation; "native" requires MEX.
arguments
    stencil (1,1) struct
    U (:,:) double {mustBeFinite}
    options.operation (1,1) string {mustBeMember(options.operation,["normal","transpose","adjoint"])} = "normal"
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
    options.backend (1,1) string {mustBeMember(options.backend,["auto","matlab","native"])} = "auto"
end
useNative=options.backend~="matlab";
if options.backend=="auto"
    % Measured MEX call/validation overhead dominates tiny stencils. Keep
    % small or known-unsupported storage on the inexpensive portable path.
    useNative=numel(U)>=4096 && ~issparse(U) && nativeWork(stencil,size(U,2))>=16384;
end
if useNative
    binary=fullfile(fileparts(mfilename('fullpath')),'private',['stencilApplyMex.',mexext]);
    if exist(binary,'file')==3
        record=stencil;
        if isfield(record,'Storage'),record.Storage=char(string(record.Storage));end
        try
            V=stencilApplyMex(record,U,char(options.operation),options.maxBytes);
            return
        catch failure
            fallback=ismember(string(failure.identifier),["mdemat:fdm:NativeUnsupported", ...
                "MATLAB:invalidMEXFile","MATLAB:mex:ErrInvalidMEXFile"]);
            if options.backend=="native" || ~fallback
                rethrow(failure);
            end
        end
    elseif options.backend=="native"
        error('mdemat:fdm:NativeUnavailable','Build the optional stencil MEX kernel for this MATLAB platform.');
    end
end

[r,c,w]=fdmStencilEntries(stencil,options.maxBytes);
normal=options.operation=="normal";
if normal,expected=stencil.SourceSize;target=stencil.TargetSize;
else,expected=stencil.TargetSize;target=stencil.SourceSize;end
if size(U,1)~=expected,error('mdemat:fdm:Shape','Stencil input has the wrong row count.');end
q=size(U,2);fdmBudget(16*target*q+64*numel(w),options.maxBytes);
if isempty(w)
    prototype=U; % Zero action retains the declared input storage and axes.
elseif issparse(U)
    prototype=U+w(1); % Preserve the original sparse/full result convention.
else
    prototype=zeros(1,'like',U)+w(1); % A type witness needs no full input copy.
end
V=zeros(target,q,'like',prototype);
if isempty(w)||q==0,return;end
if options.operation=="adjoint",w=conj(w);end
if ~normal,tmp=r;r=c;c=tmp;end
% Scatter reductions perform O(nnz*q) work and preserve repeated targets.
% No sparse/dense global operator is constructed during this action.
% Match the reduction's class: SUM retains single but promotes integers to
% double. A scalar witness keeps mixed-precision/scalar rules without
% retaining a full product while evaluating the next field.
fill=cast(0,'like',sum(real(full(w(1).*zeros(1,'like',U)))));
for field=1:q
    V(:,field)=accumarray(r,w.*U(c,field),[target,1],@sum,fill);
end
end

function work=nativeWork(stencil,fields)
work=Inf; % Malformed records still reach the normal complete validation.
if ~all(isfield(stencil,{'Storage','Kernel'})) || ...
        ~isstruct(stencil.Kernel) || ~isscalar(stencil.Kernel),return;end
k=stencil.Kernel;
if ~(ischar(stencil.Storage)||isstring(stencil.Storage)&&isscalar(stencil.Storage)),return;end
kind=string(stencil.Storage);
if ~isscalar(kind),return;end
if kind=="indexed" && isfield(k,'Weights')
    weights=k.Weights;entries=numel(weights);
elseif kind=="uniform" && all(isfield(k,{'InteriorRows','Weights','Boundary'})) && ...
        isstruct(k.Boundary) && isscalar(k.Boundary) && isfield(k.Boundary,'Weights')
    weights=k.Weights;
    if ~isa(k.Boundary.Weights,'double')||issparse(k.Boundary.Weights),work=0;return;end
    entries=numel(k.InteriorRows)*numel(weights)+numel(k.Boundary.Weights);
else,return;
end
if ~isa(weights,'double') || issparse(weights),work=0;return;end
work=entries*max(1,fields);
end
