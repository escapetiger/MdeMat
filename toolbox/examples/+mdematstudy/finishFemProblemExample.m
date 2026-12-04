function result=finishFemProblemExample(problem,space,solution,report,exact,options)
%FINISHFEMPROBLEMEXAMPLE Assess a retained FEM field without changing its PDE.
% The exact callback takes physical coordinates. All norms use positive
% physical quadrature; LInf is the maximum over those quadrature samples.
referenceSource=mdematstudy.referenceSource(exact,fields="U");
plan=mdemat.common.fem.samplingPlan(space,max(6,options.degree+3));
values=mdemat.common.fem.sampleField(space,solution.U,plan,valueLayout="fieldsFirst");
assessment=mdemat.utils.analyze.weightedError(values,exact(plan.Coordinates),plan.Weights);
accuracy=table(space.NGlobalDofs,assessment.L1,assessment.L2,assessment.LInf, ...
    'VariableNames',{'Dofs','L1','L2','LInf'});
accuracy.Properties.UserData=struct('Norm',"Positive physical quadrature; sampled LInf", ...
    'MeshType',options.meshType,'MeshSeed',options.meshSeed,'Method',options.method, ...
    'Reference',"Same physical PDE and exact field for all discretizations");
tables=struct('Accuracy',accuracy);viewer=[];time=[];
if isfield(solution,'Time'),time=solution.Time;end
if options.plot
    display=mdemat.common.fem.interiorSamplingPlan(space,mdemat.utils.visual.samplingResolution(options.degree),closedCells=true);
    sampled=mdemat.common.fem.sampleField(space,solution.U,display,valueLayout="fieldsFirst");
    args={'coordinates',display.Coordinates};
    if isfield(display,'Connectivity'),args=[args,{'connectivity',display.Connectivity}];end
    samples=mdemat.data.sample.fieldSamples(sampled,args{:});
    graph=space.Mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
    samples.Mesh=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
    modes=["1d","2d","points"];
    panel=struct('Mode',modes(space.NDims),'Field','U','ComponentId',1,'DatasetIds',"NUMERIC");
    layout=struct('Name',problem+"_"+options.method,'Size',[1,1],'Panels',panel);
    viewer=mdemat.utils.visual.Visualizer(layout);
    viewer.render(struct('NUMERIC',struct('Type','numeric','Data',struct('U',samples))),time=time);
end
manifest=struct();
if strlength(options.outputDirectory)>0
    manifest=mdemat.utils.io.writeTables(options.outputDirectory,tables,prefix=problem+"_"+options.method, ...
        metadata=struct('Version','1.0.0','MeshType',options.meshType,'MeshSeed',options.meshSeed, ...
        'Method',options.method),createDirectory=true,overwrite=options.overwrite);
end
% Solution.Space is the sole spatial owner in this result. Keeping another
% descriptor in Details would reconstruct the same large space twice on IPC.
details=struct('Discretization',"fem", ...
    'Solver',struct('Method',options.method,'SpaceClass',string(class(space))), ...
    'Coordinates',plan.Coordinates,'Exact',exact(plan.Coordinates));
if isfield(options,'integrator'),details.Solver.Integrator=options.integrator;end
result=mdemat.common.execution.exampleResult(problem,"accuracy",options.meshType, ...
    solution=solution,tables=tables,report=report,manifest=manifest,visualization=viewer,details=details);
result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
end
