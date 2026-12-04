function location=locatePoints(mesh,X,options)
%LOCATEPOINTS One-shot affine point location; retain a PointLocator to reuse maps.
%   All closed-cell incidences are sorted by point and cell, with CSR Offsets
%   and Outside flags. Grid reference coordinates are centered; simplex
%   coordinates use {xi>=0,sum(xi)<=1}. No extrapolation is performed.
arguments
    mesh (1,1) mdemat.data.mesh.Mesh
    X double {mustBeReal,mustBeFinite}
    options.tolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 0
    options.batchSize (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 1024
    options.maxBytes (1,1) double {mustBePositive,mustBeFinite} = 128*1024^2
end
if isa(mesh,'mdemat.data.mesh.Grid')
    locator=mdemat.common.geometry.GridPointLocator(mesh);
elseif isa(mesh,'mdemat.data.mesh.Triangulation')
    locator=mdemat.common.geometry.SimplexPointLocator(mesh,cacheBytes=options.maxBytes/4);
else
    error('mdemat:geometry:PointLocation','Point location supports affine Grid and Triangulation geometry.');
end
location=locator.locate(X,tolerance=options.tolerance,batchSize=options.batchSize,maxBytes=options.maxBytes);
end
