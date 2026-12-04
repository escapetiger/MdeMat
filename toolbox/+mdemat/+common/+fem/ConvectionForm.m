classdef ConvectionForm < mdemat.common.fem.BilinearForm
    %CONVECTIONFORM a(v,u)=integral conj(v) b(x).grad(u).
    %   b is a constant d-vector, d-by-nq physical callback, or an explicit
    %   Layout="cell" record with d-by-nCells values and unique ElementIds.
    %   This is the advective bilinear form, not div(b*u) or a DG face flux.
    methods
        function obj=ConvectionForm(varargin)
            obj@mdemat.common.fem.BilinearForm(varargin{:});
        end
    end
    methods (Access=protected)
        function A=localMatrix(obj,geometry,xi,w,cellId)
            [T,U]=obj.tabulatePair(xi,cellId,1);
            if obj.Test.Element.ValueShape~=1||obj.Trial.Element.ValueShape~=1
                error('mdemat:fem:ValueShape','Convection requires scalar test and trial fields.');
            end
            nq=numel(w);d=obj.Test.NDims;
            X=geometry.Origin+geometry.Jacobian*xi;
            b=vectorSamples(obj.Coefficient,X,d,cellId);
            gradient=reshape(U.Gradients,obj.Trial.NLocalDofs,d,nq);
            advective=sum(gradient.*reshape(b,1,d,nq),2);
            A=obj.integratePair(reshape(T.Values,obj.Test.NLocalDofs,1,nq), ...
                advective,ones(1,1,nq),geometry,w);
        end
    end
end

function b=vectorSamples(value,X,d,cellId)
nq=size(X,2);
sampled=isa(value,'function_handle');
if sampled
    b=value(X);
elseif isstruct(value)
    if ~isscalar(value)||~all(isfield(value,{'Layout','ElementIds','Values'}))||~isequal(string(value.Layout),"cell")
        error('mdemat:fem:Coefficient','Expected an explicit cell coefficient record.');
    end
    ids=value.ElementIds;
    if ~isnumeric(ids)||~isreal(ids)||~isvector(ids)||any(~isfinite(ids)|ids~=fix(ids)|ids<1)||numel(unique(ids))~=numel(ids)
        error('mdemat:fem:Coefficient','Cell IDs must be distinct positive integers.');
    end
    index=find(ids==cellId);
    if numel(index)~=1||~isnumeric(value.Values)||numel(value.Values)~=d*numel(ids)
        error('mdemat:fem:CoefficientShape','A vector cell record needs d entries for every selected cell.');
    end
    values=reshape(value.Values,d,[]);b=values(:,index);
else
    b=value;
end
if isnumeric(b)&&isscalar(b)&&b==0
    b=zeros(d,nq);
elseif isnumeric(b)&&isvector(b)&&numel(b)==d&&(~sampled||isequal(size(b),[d,1]))
    b=repmat(reshape(b,d,1),1,nq);
elseif ~(isnumeric(b)&&isequal(size(b),[d,nq]))
    error('mdemat:fem:CoefficientShape','Convection requires a d-vector or d-by-nq samples.');
end
if ~isreal(b)||any(~isfinite(b),'all')
    error('mdemat:fem:Coefficient','Convection samples must be finite real values.');
end
end
