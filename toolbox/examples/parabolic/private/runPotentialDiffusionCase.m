function result=runPotentialDiffusionCase(options,caseName,optionInfo)
%RUNPOTENTIALDIFFUSIONCASE Shared DoC-LDG execution for fixed diffusion laws.
% The public heat and porous-medium entries supply their own resolved data.
% The model selector is private; it cannot silently change a public problem.
arguments
    options (1,1) struct
    caseName (1,1) string {mustBeMember(caseName,["smooth","porous-medium"])}
    optionInfo (1,1) struct
end
plotSchedule=mdemat.application.experiment.observationPlan(options);
options.caseName=caseName;
% A built-in name selects a real ordinary method; custom objects keep the original API.
if ~isempty(options.integrator)&&(isstring(options.integrator)||ischar(options.integrator))
    options.integrator=mdemat.common.ode.createIntegrator(string(options.integrator));
end

n=options.resolution;p=options.degree;T=options.finalTime;
if options.caseName=="smooth"
    bounds=[0,1];diffusivity=.1;initial=@(X)1+.2*sin(2*pi*X);
    exact=@(X)1+.2*exp(-4*pi^2*diffusivity*T)*sin(2*pi*X);
    reference=@(X,t)1+.2*exp(-4*pi^2*diffusivity*t)*sin(2*pi*X);
    problem=mdemat.application.parabolic.potentialDiffusionProblem(@(u)diffusivity*u, ...
        @(u)diffusivity+zeros(size(u)),initial,diffusivityBound=diffusivity);
else
    if 12*sqrt(1+T)>=25
        error('mdemat:example:DoCReferenceDomain', ...
            'The Barenblatt reference must stay strictly inside [-5,5]: require 12*sqrt(1+finalTime)<25. Reduce finalTime, or use an expanded domain or a suitable periodic reference in a separate study.');
    end
    bounds=[-5,5];initial=@(X)barenblatt(X,1);exact=@(X)barenblatt(X,1+T);
    reference=@(X,t)barenblatt(X,1+t);
    problem=mdemat.application.parabolic.potentialDiffusionProblem(@(u)u.^3,@(u)3*u.^2, ...
        initial,diffusivityBound=8,secant=@(a,b)a.^2+a.*b+b.^2);
end
referenceSource=mdematstudy.referenceSource(reference,fields="U");
% A mild nonuniformity exercises local physical trace bounds. Both mesh
% families use these identical physical knots; topology ordering may differ.
nodes=linspace(bounds(1),bounds(2),n+1);h=diff(bounds)/n;
nodes=nodes+.08*h*sin(2*pi*(0:n)/n);
if options.meshType=="structured"
    mesh=mdemat.data.mesh.Grid({nodes});
else
    cells=flipud([(1:n).',(2:n+1).']);
    if options.meshSeed>0
        % This one-dimensional preset keeps the same physical knots;
        % the local seed controls only independent cell ordering.
        stream=RandStream('mt19937ar','Seed',options.meshSeed);
        cells=cells(randperm(stream,n),:);
    end
    mesh=mdemat.data.mesh.Triangulation(nodes(:),cells);
    mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh,bounds));
end
space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",p,conformity="L2"));
% A conservative explicit step for this example, not a universal nonlinear CFL.
% Reduce it when changing the law/degree or use an appropriate implicit ODE.
dt=options.dt;
if isempty(dt)
    dt=.08*min(diff(nodes))^2/(max(problem.DiffusivityBound,eps)*(p+1)^4);
else
    validateattributes(dt,{'double'},{'real','finite','scalar','positive'});
end
live=[];observer=[];
if options.plot
    displayPlan=mdemat.common.fem.interiorSamplingPlan(space,mdemat.utils.visual.samplingResolution(p),closedCells=true);
    graph=mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
    meshView=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
    live=mdematstudy.LiveField(true,@(value)acceptedSamples(space,displayPlan,meshView,value),"DoC",1,T,plotTimes=plotSchedule.RequestedTimes,reference=reference);
    observer=@(event,value)live.update(event,value);
end
[solution,report]=mdemat.application.parabolic.solvePotentialDiffusion(problem,space,[0,T], ...
    dt=dt,integrator=options.integrator,observer=observer);
if ~isempty(live),live.close();end
if solution.Time~=T
    error('mdemat:example:IncompleteRun','The accuracy example requires integration through finalTime.');
end
plan=mdemat.common.fem.samplingPlan(space,max(6,2*p+3));
values=mdemat.common.fem.sampleField(space,solution.U,plan,valueLayout="fieldsFirst");
assessment=mdemat.utils.analyze.weightedError(values,exact(plan.Coordinates),plan.Weights);
accuracy=table(options.caseName,options.meshType,n,p,space.NGlobalDofs,solution.Time, ...
    assessment.L1,assessment.L2,assessment.LInf,report.MassChange, ...
    'VariableNames',{'Case','MeshType','Cells','Degree','Dofs','Time','L1','L2','LInf','MassChange'});
accuracy.Properties.UserData=struct('Equation','u_t=(A(u))_xx','Field','u','ComponentIds',1, ...
    'SpatialNorm','physical positive quadrature','Reference',char(options.caseName), ...
    'Scope','One-resolution physical-error check; not a convergence-rate certificate');
result=struct('Version','1.0.0','Mesh',mesh,'Space',space,'Problem',problem,'Solution',solution,'Report',report, ...
    'Tables',struct('Accuracy',accuracy),'Manifest',struct(),'Visualization',[]);
if options.plot
    display=mdemat.common.fem.interiorSamplingPlan(space,mdemat.utils.visual.samplingResolution(p),closedCells=true);
    sampled=mdemat.common.fem.sampleField(space,solution.U,display,valueLayout="fieldsFirst");
    field=mdemat.data.sample.fieldSamples(sampled,coordinates=display.Coordinates,connectivity=display.Connectivity);
    graph=mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
    field.Mesh=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
    panel=struct('Mode','1d','Field','U','ComponentId',1,'DatasetIds',"DoC");
    layout=struct('Name',"DoC",'Size',[1,1],'Panels',panel);
    result.Visualization=mdemat.utils.visual.Visualizer(layout);
    result.Visualization.render(struct('DoC',struct('Type','numeric','Data',struct('U',field))),time=T);
end
if strlength(options.outputDirectory)>0
    [~,entryId]=fileparts(optionInfo.EntryFile);
    result.Manifest=mdemat.utils.io.writeTables(options.outputDirectory,result.Tables,prefix=caseName+"_diffusion", ...
        metadata=struct('Version','1.0.0','Study',entryId,'MeshType',options.meshType), ...
        createDirectory=true,overwrite=options.overwrite);
end
result=mdemat.common.execution.exampleResult("parabolic","accuracy",options.meshType, ...
    solution=result.Solution,tables=result.Tables,report=result.Report,manifest=result.Manifest, ...
    visualization=result.Visualization,details=result);
result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
result.Details.Options=optionInfo;

end
function u=barenblatt(x,time)
u=time^(-1/4)*sqrt(max(0,1-x.^2/(12*sqrt(time))));
end
function samples=acceptedSamples(space,plan,mesh,value)
values=mdemat.common.fem.sampleField(space,value.U,plan,valueLayout="fieldsFirst");
samples=mdemat.data.sample.fieldSamples(values,coordinates=plan.Coordinates,connectivity=plan.Connectivity);
samples.Mesh=mesh;
end
