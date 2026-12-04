function result=finiteDifferenceBenchmark(options)
%FINITEDIFFERENCEBENCHMARK Reproducible sparse/stencil action measurements.
%   Structured differences use tensor factors; simplicial meshes use local
%   polynomial-exact generalized stencils. Each sparse/matrix-free pair is
%   compared within its own discretization, including its complex adjoint.
%   TIMEIT measures independent preparation and warmed actions. The one cold
%   matrix assembly uses TIC/TOC; repeated matrix() calls would time a cache.
%   WHOS records visible MATLAB values, not process peak or object heap size.
arguments
    options.resolution (1,2) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = [64,48]
    options.fields (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 2
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])} = "structured"
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite} = 0
    options.plot (1,1) logical = false
    options.outputDirectory (1,1) string = ""
    options.overwrite (1,1) logical = false
    options.smoke (1,1) logical = false
end
if options.smoke,options.plot=false;options.outputDirectory="";options.resolution=[8,6];end
mesh=mdemat.common.geometry.boxMesh([0,1,-1,2],options.resolution, ...
    type=options.meshType,seed=options.meshSeed);
setup=@()prepareOperator(mesh);operator=setup();plan=operator.Plan;
clock=tic;A=operator.matrix();assemblySeconds=toc(clock);
n=size(A,1);U=reshape(sin(1:n*options.fields),n,options.fields)+1i;
action=@()operator.apply(U);explicit=@()A*U;
expected=explicit();actual=action();
discrepancy=norm(actual-expected,'fro')/max(1,norm(expected,'fro'));
adjoint=operator.apply(U,operation="adjoint");
adjointDiscrepancy=norm(adjoint-A'*U,'fro')/max(1,norm(A'*U,'fro'));
if discrepancy>1e-12||adjointDiscrepancy>1e-12
    error('mdemat:fdm:BenchmarkDiscrepancy','Sparse/stencil actions or adjoints disagree.');
end
p=whos('plan');a=whos('A');
summary=table(n,options.fields,timeit(setup),assemblySeconds,timeit(explicit),timeit(action), ...
    p.bytes,a.bytes,discrepancy,adjointDiscrepancy, ...
    'VariableNames',{'Samples','Fields','PlanSeconds','SparseAssemblySeconds', ...
    'SparseActionSeconds','MatrixFreeActionSeconds','PlanBytes','SparseBytes', ...
    'RelativeDiscrepancy','AdjointRelativeDiscrepancy'});
summary.Properties.UserData=struct('AssemblyTiming','One uncached public matrix() call; tic/toc', ...
    'StorageScope','Visible plan and sparse values measured by whos; excludes process peak and object heap', ...
    'ActionScope','Each sparse/stencil pair represents its own mesh discretization');
details=struct('MATLAB',version,'Computer',computer,'Resolution',options.resolution, ...
    'Mesh',mesh,'SpatialOperator',operator,'Plan',plan.Settings);
viewer=[];
if options.plot
    viewer=mdemat.utils.visual.createFigure(name="Finite difference actions");
    ax=axes(viewer);bar(ax,[summary.SparseActionSeconds,summary.MatrixFreeActionSeconds]);
    set(ax,'XTick',1:2,'XTickLabel',{'Sparse','Matrix free'});ylabel(ax,'Seconds');
end
manifest=struct();tables=struct('Performance',summary);
if strlength(options.outputDirectory)>0
    manifest=mdemat.utils.io.writeTables(options.outputDirectory,tables,prefix="finite_differences", ...
        metadata=struct('Version','1.0.0','MeshType',options.meshType,'MeshSeed',options.meshSeed), ...
        createDirectory=true,overwrite=options.overwrite);
end
result=mdemat.common.execution.exampleResult("fdm","benchmark",options.meshType, ...
    state=operator,tables=tables,manifest=manifest,visualization=viewer,details=details);
end

function operator=prepareOperator(mesh)
if isa(mesh,'mdemat.data.mesh.Grid')
    operator=mdemat.common.fdm.LaplacianOperator(mesh);
else
    operator=mdemat.common.fdm.GeneralizedLaplacianOperator(mesh);
end
operator.prepare();
end
