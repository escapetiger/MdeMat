function partners=reflectionPartners(velocities,options)
%REFLECTIONPARTNERS Mirror permutations of a finite Cartesian velocity set.
%   P=reflectionPartners(V) accepts physical velocities in d-by-nv columns.
%   V(:,P(j,a)) equals V(:,j) with coordinate a negated. Each column of P
%   is an involution and the coordinate reflections commute. Zero normal
%   velocities are fixed. Coordinates and weights are interpreted as double;
%   Cartesian sign flips must match exactly, including for very long flights.
%   weights=w requires a positive finite velocity measure invariant under
%   these permutations. Specular reflection preserves f, not a rescaled f.
%   Construct near-symmetric quadrature nodes as explicit sign orbits before
%   calling this function; it never rounds or symmetrizes the physical data.
arguments
    velocities
    options.weights = ones(size(velocities,2),1)
end
if ~isnumeric(velocities)||~isreal(velocities)||~ismatrix(velocities)|| ...
        isempty(velocities)||any(~isfinite(velocities),'all')
    error('mdemat:geometry:ReflectionVelocities','Supply finite real d-by-nv velocity columns.');
end
velocities=full(double(velocities));[d,nv]=size(velocities);
if size(unique(velocities.','rows'),1)~=nv
    error('mdemat:geometry:ReflectionUnique','Velocity columns must be distinct.');
end
weights=options.weights;
if ~isnumeric(weights)||~isreal(weights)||~isvector(weights)|| ...
        numel(weights)~=nv||any(~isfinite(weights),'all')||any(weights<=0,'all')
    error('mdemat:geometry:ReflectionWeights','Supply one positive finite weight per velocity.');
end
weights=full(double(weights(:)));partners=zeros(nv,d);
for axis=1:d
    for j=1:nv
        reflected=velocities(:,j);reflected(axis)=-reflected(axis);
        % Negating one binary floating-point coordinate is exact. A loose
        % node match would describe unequal speeds, whose trajectory error
        % can grow to order one over sufficiently long reflected flights.
        selected=find(all(velocities==reflected,1),1);
        if isempty(selected)
            error('mdemat:geometry:ReflectionClosure', ...
                'Velocity %d has no mirror partner in coordinate %d.',j,axis);
        end
        partners(j,axis)=selected;
    end
    permutation=partners(:,axis);
    if any(partners(permutation,axis)~=(1:nv).')
        error('mdemat:geometry:ReflectionInvolution','Each mirror permutation must be its own inverse.');
    end
    if any(weights~=weights(permutation))
        error('mdemat:geometry:ReflectionWeightSymmetry', ...
            'Mirror partners must have equal velocity weights.');
    end
    for previous=1:axis-1
        if any(partners(partners(:,axis),previous)~=partners(partners(:,previous),axis))
            error('mdemat:geometry:ReflectionCommutation','Coordinate mirror permutations must commute.');
        end
    end
end
end
