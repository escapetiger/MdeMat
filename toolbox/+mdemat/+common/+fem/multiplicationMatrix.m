function matrix=multiplicationMatrix(space,field,options)
%MULTIPLICATIONMATRIX Mass-normalized multiplication M^-1 M[field].
%   A numeric value is scalar or one scalar per cell. A callback returns one
%   scalar per physical point, in the same sampling order as space.feval.
arguments
    space (1,1) mdemat.common.fem.Space
    field {mustBeA(field,{'numeric','function_handle'})}
    options.args={}
    options.maxBytes (1,1) double {mustBeFinite,mustBePositive} = 256*2^20
end
ng=space.NGlobalDofs; nl=space.NLocalDofs; ne=space.NMeshElements;
if ~isempty(space.Element.Recipe)
    if isnumeric(field)&&isscalar(field)
        assert(isfinite(field),'mdemat:fem:MultiplierShape','Multiplier must be finite.');
        matrix=field*speye(ng);return
    end
    if space.Conformity=="L2",entries=ng*nl;else,entries=ng^2;end
    assert(isfinite(entries)&&16*entries<=options.maxBytes,'mdemat:fem:MultiplicationBudget', ...
        'Explicit normalized multiplication exceeds maxBytes; compose applyMass with solveMass for actions.');
    if isnumeric(field)
        assert(isvector(field)&&numel(field)==ne&&all(isfinite(field),'all'), ...
            'mdemat:fem:MultiplierShape','Supply one finite scalar per cell.');
        coefficient=struct('Layout',"cell",'ElementIds',(1:ne).','Values',reshape(field,1,1,ne));
    else
        coefficient=@(X)multiplierSamples(field,X,options.args);
    end
    mass=mdemat.common.fem.assembleMass(space);
    weighted=mdemat.common.fem.assembleMass(space,space,coefficient=coefficient);
    solver=mdemat.common.linalg.DirectSolver(method="direct",preconditioner="none");
    matrix=solver.solve(A=mass,b=weighted);return
end
if isnumeric(field)
    if isscalar(field), field=repmat(field,ne,1); end
    assert(isvector(field) && numel(field)==ne && all(isfinite(field),'all'), ...
        'mdemat:fem:MultiplierShape','Supply a finite scalar or one multiplier per cell.');
    matrix=spdiags(kron(field(:),ones(nl,1)),0,ng,ng);
    return
end

function samples=multiplierSamples(field,X,args)
samples=field(reshape(X,size(X,1),[]),args{:});
assert(isnumeric(samples)&&all(isfinite(samples),'all')&&numel(samples)==size(X,2)*size(X,3), ...
    'mdemat:fem:MultiplierShape','A multiplier must return one finite scalar per physical point.');
samples=reshape(samples,1,size(X,2),size(X,3));
end
volume=space.Element.volumeData(); nq=volume.NPoints;
samples=space.feval(field,volume.Nodes,args=options.args);
assert(size(samples,1)==nq*ne && size(samples,2)==1, ...
    'mdemat:fem:MultiplierShape','A multiplier must return one scalar per physical point.');
values=full(volume.Values);
chunkSize=max(1,floor(2^19/max(1,nq+nl*nq+nl^2)));
matrix=sparse(ng,ng);
for first=1:chunkSize:ne
    elements=first:min(first+chunkSize-1,ne);
    rows=reshape((elements-1)*nq+(1:nq).',[],1);
    weights=volume.Weights(:).*reshape(full(samples(rows)),nq,[]);
    local=pagemtimes(conj(values).*reshape(weights,1,nq,[]),values.');
    local=space.Element.solveMoments(local);
    matrix=matrix+mdemat.common.fem.scatterMatrix(space,space,mdemat.common.fem.localMatrixBlock(space,space,reshape(local,nl,nl,[]),testElements=elements));
end
end
