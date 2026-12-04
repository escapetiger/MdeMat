function [mesh,operator,points]=fdmExampleMesh(bounds,resolution,options)
%FDMEXAMPLEMESH Actual Cartesian or generalized nodal-difference sampling.
%   Periodic simplices use the operator's quotient-node coordinates, never
%   all mesh vertices as an assumed unknown layout.
arguments
    bounds (1,:) double
    resolution (1,:) double
    options.meshType (1,1) string = "structured"
    options.meshSeed (1,1) double = 0
    options.periodic (1,1) logical = false
end
mesh=mdemat.common.geometry.boxMesh(bounds,resolution,type=options.meshType, ...
    seed=options.meshSeed,periodic=options.periodic);
if options.meshType=="unstructured"
    operator=mdemat.common.fdm.GeneralizedLaplacianOperator(mesh,periodic=options.periodic);
    plan=operator.Plan;points=plan.Points;
else
    operator=mdemat.common.fdm.LaplacianOperator(mesh,periodic=options.periodic);
    operator.prepare();axes=mesh.Vertices;
    if options.periodic
        for axis=1:numel(axes),axes{axis}=axes{axis}(1:end-1);end
    end
    coordinates=cell(size(axes));[coordinates{:}]=ndgrid(axes{:});
    points=zeros(numel(axes),numel(coordinates{1}));
    for axis=1:numel(axes),points(axis,:)=coordinates{axis}(:).';end
end
end
