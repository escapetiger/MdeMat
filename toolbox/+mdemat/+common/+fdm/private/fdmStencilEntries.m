function [rows,columns,values] = fdmStencilEntries(stencil,maxBytes)
%FDMSTENCILENTRIES Validate mutable public records and expand only local nnz.
fields={'Version','SourceSize','TargetSize','DerivativeOrder','Storage','Kernel','Certificate'};
if ~isstruct(stencil)||~isscalar(stencil)||~all(isfield(stencil,fields))||stencil.Version~=1 || ...
        ~validSize(stencil.SourceSize)||~validSize(stencil.TargetSize)
    error('mdemat:fdm:InvalidStencil','Invalid versioned stencil record.');
end
n=stencil.TargetSize;k=stencil.Kernel;
switch string(stencil.Storage)
    case "indexed"
        [rows,columns,values]=indexed(k,n,stencil.SourceSize,maxBytes);
    case "uniform"
        if ~isstruct(k)||~all(isfield(k,{'InteriorRows','Offsets','Weights','BoundaryRows','Boundary'}))
            error('mdemat:fdm:InvalidStencil','Invalid uniform stencil kernel.');
        end
        interior=k.InteriorRows(:); boundary=k.BoundaryRows(:); offsets=k.Offsets(:); w=k.Weights(:);
        if numel(offsets)~=numel(w)||~isequal(sort([interior;boundary]),(1:n).') || ...
                any(~isfinite(offsets)|offsets~=fix(offsets))||any(~isfinite(w))
            error('mdemat:fdm:InvalidStencil','Uniform kernel must partition the targets and have finite weights.');
        end
        fdmBudget(24*(numel(interior)*numel(w)+numel(k.Boundary.Weights)),maxBytes);
        rows=repmat(interior,numel(w),1); columns=rows+repelem(offsets,numel(interior));
        values=repelem(w,numel(interior));
        [r,c,v]=indexed(k.Boundary,numel(boundary),stencil.SourceSize,maxBytes);
        rows=[rows;boundary(r)];columns=[columns;c];values=[values;v];
        if any(columns<1|columns>stencil.SourceSize)
            error('mdemat:fdm:InvalidStencil','Uniform offsets leave the source range.');
        end
    otherwise
        error('mdemat:fdm:InvalidStencil','Unknown stencil storage.');
end
end
function yes=validSize(n)
yes=isnumeric(n)&&isscalar(n)&&isreal(n)&&isfinite(n)&&n>=1&&n==fix(n)&&n<=flintmax;
end
function [r,c,v]=indexed(k,n,source,maxBytes)
if ~isstruct(k)||~all(isfield(k,{'RowOffsets','ColumnIds','Weights'}))
    error('mdemat:fdm:InvalidStencil','Invalid indexed stencil kernel.');
end
o=k.RowOffsets(:);c=k.ColumnIds(:);v=k.Weights(:);
if numel(o)~=n+1||o(1)~=1||o(end)~=numel(v)+1||numel(c)~=numel(v)|| ...
        any(~isfinite(o)|o~=fix(o))||any(diff(o)<=0)|| ...
        any(~isfinite(c)|c~=fix(c)|c<1|c>source)||any(~isfinite(v))
    if n==0 && isequal(o,1) && isempty(c) && isempty(v),r=zeros(0,1);return;end
    error('mdemat:fdm:InvalidStencil','Indexed row offsets, columns or weights are invalid.');
end
fdmBudget(24*numel(v)+8*(n+1),maxBytes);
if n==0,r=zeros(0,1);return;end
r=repelem((1:n).',diff(o));
r=r(:); % One target with several entries must still be a column of subscripts.
end
