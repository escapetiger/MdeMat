function scale = timeStepScale(space,degree,method,coefficient)
%TIMESTEPSCALE Resolution rate for a declared DG/SLDG discretization.
%   This is a scale, not a stability certificate. The equation owner chooses
%   a safety factor or explicit step and configures the ODE integrator.
arguments
    space (1,1) mdemat.common.fem.Space
    degree (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative,mustBeInteger}
    method (1,1) string {mustBeMember(method,["uwdg","sldg","diffusion"])}
    coefficient double {mustBeReal,mustBeFinite}
end
h=space.Mesh.computeMeasure();
metric='minimum grid width';
if isa(space.Mesh,'mdemat.data.mesh.Triangulation')
    % Edge length misses arbitrarily small simplex altitudes. Use the exact
    % vertex-defined facet area and cell volume; this is still a resolution
    % scale, rather than a proof of the chosen time integrator's stability.
    topology=space.Topology;facets=topology.CellEntities{space.NDims};
    volume=abs(space.Mesh.computeElementJacobianDeterminants())*space.Element.Geometry.magnitude();
    area=topology.Facets.Measure(facets);
    height=space.NDims*volume(:)./area;
    h=min(height,[],'all');metric='minimum simplex altitude';
end
switch method
    case "uwdg"
        rate=(2*degree+1)*sum(abs(coefficient))/h;
        formula='CFL*h/((2p+1)*norm(velocity,1))';
    case "sldg"
        rate=sum(abs(coefficient))/h;
        formula='CFL*h/norm(velocity,1); displacement scale';
    case "diffusion"
        rate=space.NDims*norm(coefficient,2)*(2*degree+1)^4/h^2;
        formula='CFL*h^2/(d*norm(D,2)*(2p+1)^4)';
end
scale=struct('Rate',rate,'Formula',formula,'LengthScale',h,'Metric',metric,'StabilityCertified',false);
end
