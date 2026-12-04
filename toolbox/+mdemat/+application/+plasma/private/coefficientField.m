function field = coefficientField(space, coefficients)
%COEFFICIENTFIELD Scalar FE field callback consumed by the multiplier stage.
%   Explicit expansions retain their owned bulk quadrature convention. Native
%   interval elements reconstruct C_h at the physical coordinates supplied by
%   the consumer. Positive volume Gauss points belong to one cell; no DG
%   traces are averaged. At an exact interior interface this callback chooses
%   the right trace, and at the physical upper endpoint the final cell.
%
%   Returning a physical-field callback preserves replaceable Multiplier and
%   MultAmb stages: a research method can change their actual assembly.
assert(space.NDims==1 && space.Element.ValueShape==1 && ...
    ismatrix(coefficients) && isequal(size(coefficients),[space.NGlobalDofs,1]) && ...
    all(isfinite(coefficients),'all'), ...
    'mdemat:plasma:Multiplier','Use one finite scalar interval coefficient field.');
if isempty(space.Element.Recipe)
    field = @(X)reshape(space.eval([],coefficients),1,[]);
    return
end
ne = space.NMeshElements;
lower = zeros(1,ne);upper = lower;origins = lower;jacobians = lower;
for cellId = 1:ne
    geometry = space.cellGeometry(cellId);
    lower(cellId) = min(geometry.Vertices);upper(cellId) = max(geometry.Vertices);
    origins(cellId) = geometry.Origin;jacobians(cellId) = geometry.Jacobian;
end
[lower,cells] = sort(lower);upper = upper(cells);
assert(all(upper>lower) && isequal(lower(2:end),upper(1:end-1)), ...
    'mdemat:plasma:MultiplierPartition','Cells must cover one gap-free, nonoverlapping interval.');
breaks = [lower,upper(end)];
field = @evaluate;

    function values = evaluate(X)
        assert(isnumeric(X) && isreal(X) && size(X,1)==1 && all(isfinite(X),'all'), ...
            'mdemat:plasma:MultiplierPoints','Supply finite physical coordinates with one row.');
        points = reshape(X,1,[]);bins = discretize(points,breaks);
        assert(all(isfinite(bins)),'mdemat:plasma:MultiplierPoints', ...
            'Multiplier coordinates must lie in the physical interval.');
        owners = cells(bins);values = zeros(1,numel(points),'like',full(coefficients([])));
        for cellId = unique(owners)
            selected = owners==cellId;
            reference = (points(selected)-origins(cellId))/jacobians(cellId);
            % Only a small selected coefficient vector becomes dense. The
            % accepted coefficient record and all sparse operators stay intact.
            local = full(coefficients(space.dofIndices(cellId),:));
            values(selected) = space.eval(reference,local,EI=cellId,coefficientLayout="selected").';
        end
    end
end
