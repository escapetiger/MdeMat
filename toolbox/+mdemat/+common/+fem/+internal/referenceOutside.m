function outside=referenceOutside(space,xi,geometry,physicalPoints)
% Closed reference-domain test, with physical-map roundoff when applicable.
% Pure reference input uses the strict 1e-11 tolerance. Physical
% input includes only coordinate/origin representation and inverse-map error;
% coordinates are never snapped. This helper is shared by physical evaluation
% and global point-incidence filtering so both use the same outside policy.
d=space.NDims;e=space.Element;base=1e-11;
if isa(e.Geometry,'mdemat.data.geometry.Simplex')
    v=e.Geometry.Vertices;A=v(:,2:end)-v(:,1);eta=A\(xi-v(:,1));simplex=true;
else
    box=e.Geometry.BBox(:);lower=box(1:2:end);width=box(2:2:end)-lower;
    A=diag(width);eta=(xi-lower)./width;simplex=false;
end
roundoff=zeros(size(eta));
if nargin>=4&&~isempty(physicalPoints)
    B=geometry.Jacobian\eye(d);P=A\B;
    coordinateError=2*eps(abs(physicalPoints))+2*eps(abs(geometry.Origin));
    mapError=abs(P)*(abs(geometry.Jacobian)*abs(xi)+abs(physicalPoints-geometry.Origin));
    roundoff=abs(P)*coordinateError+32*d*eps*(1+abs(eta)+mapError);
end
outside=any(eta< -base-roundoff,1);
if simplex
    outside=outside|sum(eta,1)>1+base+sum(roundoff,1);
else
    outside=outside|any(eta>1+base+roundoff,1);
end
end
