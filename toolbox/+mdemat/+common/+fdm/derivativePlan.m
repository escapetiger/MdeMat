function plan = derivativePlan(grid,orders,options)
%DERIVATIVEPLAN Independent tensor-product derivative factors on one Grid.
%   ORDERS(k,j) is the derivative order of term k along axis j. Node samples
%   use ndgrid/column-major order. Zero orders are implicit identities.
%   Axis closures are {axis1Faces,...}; each face is a ghostClosure record.
arguments
    grid (1,1) mdemat.data.mesh.Grid
    orders (:,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative}
    options.location (1,:) string = "node"
    options.periodic (1,:) logical = false
    options.widths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 3
    options.boundaryWidths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
    options.axisClosures (1,:) cell = {}
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end
plan=fdmPreparePlan(grid,orders,options,@defaultStencil);
end
function stencil=defaultStencil(nodes,order,settings)
args=namedargs2cell(settings);
stencil=mdemat.common.fdm.axisStencil(nodes,order,args{:});
end
