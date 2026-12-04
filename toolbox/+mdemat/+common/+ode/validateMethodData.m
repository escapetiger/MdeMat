function data=validateMethodData(data,family)
%VALIDATEMETHODDATA Check a complete coefficient record against its method family.
% Named built-ins retain their verified coefficients. Custom tableaux use the
% explicit exrk/dirk/imexrk names; a concrete subclass then owns its changes.
arguments
    data (1,1) struct
    family (1,1) string
end
fields={'Name','Family','Order','A','b','c','AI','AE','bI','bE','Steps'};
if ~isequal(sort(fieldnames(data)),sort(fields(:)))|| ...
        ~isstring(data.Name)||~isscalar(data.Name)|| ...
        ~isequal(data.Family,family)|| ...
        ~isnumeric(data.Order)||~isscalar(data.Order)||~isreal(data.Order)|| ...
        ~(isnan(data.Order)||(isfinite(data.Order)&&data.Order>0))
    error('mdemat:ode:InvalidTableau','A complete mathematical coefficient record for this family is required.');
end
for name=["A","b","c","AI","AE","bI","bE"]
    value=data.(name);
    if ~isfloat(value)||~isreal(value)||any(~isfinite(value),'all')
        error('mdemat:ode:InvalidTableau','Every coefficient array must contain finite real floating-point values.');
    end
end
if ismember(family,["erk","dirk"]),unused=["AI","AE","bI","bE"];
elseif family=="imex",unused=["A","b"];
else,unused=strings(1,0);end
for name=unused
    if ~isempty(data.(name)),error('mdemat:ode:InvalidTableau','A method record cannot contain another family''s unused coefficients.');end
end
tableau=rmfield(data,{'Name','Family','Steps'});
validated=mdemat.common.ode.methodData(data.Name,tableau=tableau);
if ~isequaln(validated,data)
    error('mdemat:ode:InvalidTableau','Method name, family, history count and numerical coefficients disagree.');
end
end
