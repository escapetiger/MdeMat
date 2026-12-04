function definition=restoreCoefficientDefinition(description)
%RESTORECOEFFICIENTDEFINITION Decode the approximation.* coefficient record grammar.
% This fixed decoder imports one coefficient definition. It does
% not route spaces, meshes, quadratures or arbitrary saved class constructors.
arguments
    description (1,1) struct
end
expected={'data';'schemaVersion';'type'};
if ~isequal(sort(fieldnames(description)),expected)||~isequal(description.schemaVersion,1)|| ...
        ~ischar(description.type)||~isrow(description.type)||~ismember(description.type,{'approximation.linear','approximation.modal','approximation.nodal'})|| ...
        ~isstruct(description.data)||~isscalar(description.data)|| ...
        ~isequal(sort(fieldnames(description.data)),{'basis';'design';'mass'})
    error('mdemat:persistence:InvalidDescriptor','Invalid historical coefficient definition.');
end
basis=mdemat.data.function.restoreRepresentation(description.data.basis);
representation=erase(description.type,'approximation.');
mass=description.data.mass;design=description.data.design;
validate(mass,basis.NCodims,true);validate(design,basis.NCodims,false);
definition=struct('Basis',basis,'RepresentationType',representation,'Mass',mass,'Design',design);
end
function validate(A,n,square)
if isnumeric(A)&&isempty(A),return;end
if ~isnumeric(A)||~isfloat(A)||~ismatrix(A)||any(~isfinite(A),'all')||size(A,2)~=n||(square&&size(A,1)~=n)
    error('mdemat:persistence:InvalidDescriptor','Historical coefficient operators have invalid shape or entries.');
end
end
