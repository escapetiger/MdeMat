function result=positiveCoefficient(value,dimensions,kind)
%POSITIVECOEFFICIENT Validate fixed scalar/tensor PDE coefficient data.
%   Callback bounds are checked at the actual integration samples. They do
%   not constitute a global ellipticity proof for an arbitrary function.
if isa(value,'function_handle')
    result=@evaluate;
else
    if isstruct(value)
        if ~isscalar(value)||~all(isfield(value,{'Layout','ElementIds','Values'}))||~isequal(string(value.Layout),"cell")
            error('mdemat:application:Coefficient','Expected an explicit cell coefficient record.');
        end
        ids=value.ElementIds;
        if ~isnumeric(ids)||~isreal(ids)||~isvector(ids)||any(~isfinite(ids)|ids~=fix(ids)|ids<1)||numel(unique(ids))~=numel(ids)
            error('mdemat:application:Coefficient','Cell IDs must be distinct positive integers.');
        end
        for id=reshape(ids,1,[]),checked(zeros(dimensions,1),id);end
    else
        checked(zeros(dimensions,1),1);
    end
    result=value;
end
    function C=evaluate(X)
        C=checked(X,1);
    end
    function C=checked(X,cellId)
        n=1;if string(kind)=="diffusion",n=dimensions;end
        C=mdemat.common.fem.internal.coefficientValues(value,X,n,cellId,[n,n]);
        if ~isreal(C),error('mdemat:application:Coefficient','Physical coefficients must be real.');end
        if string(kind)=="diffusion"
            for q=1:size(C,3)
                sample=C(:,:,q);scale=max(abs(sample),[],'all');
                if scale==0,error('mdemat:application:Diffusivity','The sampled diffusion tensor must be positive definite.');end
                sample=sample/scale;[~,flag]=chol(sample/2+sample.'/2);
                if flag~=0,error('mdemat:application:Diffusivity','The sampled symmetric diffusion part must be positive definite.');end
            end
        elseif string(kind)=="density"
            if any(C<=0,'all'),error('mdemat:application:Density','Density samples must be strictly positive.');end
        elseif any(C<0,'all')
            error('mdemat:application:Coefficient','Reaction and Robin coefficients must be nonnegative.');
        end
    end
end
