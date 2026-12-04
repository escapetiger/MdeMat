function matrix = nativeMultiplier(space, field, options)
%NATIVEMULTIPLIER Default physical-field multiplier stage for native intervals.
%   M^{-1} M[field] uses positive quadrature exact through at least 3*p:
%   a degree-p scalar coefficient multiplies two degree-p basis functions.
%   This is a default Multiplier/MultAmb binding, never a force-stage bypass.
arguments
    space (1,1) mdemat.common.fem.Space
    field {mustBeA(field,{'numeric','function_handle'})}
    options.args = {}
    options.maxBytes (1,1) double {mustBeFinite,mustBePositive} = 256*2^20
end
if isnumeric(field)
    % Constants/cell constants need only the existing two-basis exactness.
    matrix=mdemat.common.fem.multiplicationMatrix(space,field, ...
        args=options.args,maxBytes=options.maxBytes);
    return
end
assert(space.Conformity=="L2" && space.Element.ValueShape==1, ...
    'mdemat:plasma:Multiplier','The native plasma multiplier requires scalar DG fields.');
entries=space.NGlobalDofs*space.NLocalDofs;
assert(isfinite(entries) && 16*entries<=options.maxBytes, ...
    'mdemat:fem:MultiplicationBudget','Explicit normalized multiplication exceeds maxBytes.');
degree=max(2*space.Element.EmbeddedSuperdegree+2,3*space.Element.Degree);
mass=mdemat.common.fem.assembleMass(space,quadratureDegree=degree,maxBytes=options.maxBytes);
weighted=mdemat.common.fem.assembleMass(space, ...
    coefficient=@samples,quadratureDegree=degree,maxBytes=options.maxBytes);
solver=mdemat.common.linalg.DirectSolver(method="direct",preconditioner="none");
matrix=solver.solve(A=mass,b=weighted);

    function values=samples(X)
        values=field(reshape(X,size(X,1),[]),options.args{:});
        assert(isnumeric(values) && all(isfinite(values),'all') && ...
            numel(values)==size(X,2)*size(X,3), ...
            'mdemat:fem:MultiplierShape','Return one finite scalar per physical point.');
        values=reshape(values,1,size(X,2),size(X,3));
    end
end
