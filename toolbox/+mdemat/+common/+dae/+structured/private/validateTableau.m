function validateTableau(integrator,coefficients)
%VALIDATETABLEAU Validate the explicit axes used by the stage recurrence.
%   This checks representation/triangularity, not order or stability claims.
s = integrator.NStages;
if nargin<2
    coefficients=struct();
    for name=["A","b","c","AI","AE","bI","bE"]
        if isprop(integrator,name),coefficients.(name)=integrator.(name);end
    end
end
if isa(integrator, 'mdemat.common.dae.structured.ImexrkIntegrator')
    checkMatrix(coefficients.AI, [s-1, s-1]);
    checkMatrix(coefficients.AE, [s, s]);
    checkVector(coefficients.bI, s-1); checkVector(coefficients.bE, s);
    checkVector(coefficients.c, s);
    if any(triu(coefficients.AI, 1) ~= 0, 'all') || any(triu(coefficients.AE, 0) ~= 0, 'all')
        invalid('Implicit/explicit additive tableaux must be lower/strictly lower triangular.');
    end
elseif isa(integrator, 'mdemat.common.dae.structured.ExrkIntegrator') || ...
        isa(integrator, 'mdemat.common.dae.structured.DirkIntegrator')
    checkMatrix(coefficients.A, [s, s]);
    checkVector(coefficients.b, s); checkVector(coefficients.c, s);
    diagonal = double(isa(integrator, 'mdemat.common.dae.structured.DirkIntegrator'));
    if any(triu(coefficients.A, diagonal) ~= 0, 'all')
        invalid('The tableau does not have the triangular structure required by this family.');
    end
end
end

function checkMatrix(value, shape)
if ~isfloat(value) || ~isreal(value) || ~isequal(size(value), shape) || any(~isfinite(value), 'all')
    invalid('Tableau matrices must have the declared finite real floating-point axes.');
end
end
function checkVector(value, count)
if ~isfloat(value) || ~isreal(value) || ~isrow(value) || numel(value) ~= count || any(~isfinite(value), 'all')
    invalid('Tableau weights and abscissas must be finite real row vectors.');
end
end
function invalid(message)
error('mdemat:ode:InvalidTableau', '%s', message);
end
