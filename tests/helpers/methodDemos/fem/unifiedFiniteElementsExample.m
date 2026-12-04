function result=unifiedFiniteElementsExample(options)
%UNIFIEDFINITEELEMENTSEXAMPLE Run small physical FEM examples without files or figures.
%   R=unifiedFiniteElementsExample() executes CG Poisson, a nonzero clamped Morley plate,
%   RT/DG mixed Poisson, Nedelec curl-curl, and the existing LDG equation on
%   a native modal DG recipe. All arrays and diagnostics are returned.
%   plot=true displays the CG solution with its actual mesh in one Figure.
%   outputDirectory explicitly exports Tables.Diagnostics as CSV/MAT/manifest.
%   These coefficient exactness/adjoint diagnostics are not physical L2 errors.
%
%   Factories return concrete common.fem.element method families. Derived
%   methods override real reference/dual/Piola stages; Element retains the
%   validation and cache boundary. Space owns incidence and coefficient axes.
%   MassForm/StiffnessForm and the other BilinearForm methods share the actual
%   localMatrix stage between assemble(), apply() and adjoint action.
%   Element recipes define canonical physical duals; Space owns incidence.
%   Coefficients are ng-by-nFields. Intrinsic vector components belong to
%   ValueShape and do not become coefficient columns. cellTabulation includes
%   physical derivative/Piola/orientation corrections exactly once; scatter
%   only adds associated rows. Modal interpolation applies moments.
%
%   assembleMass returns the physical mass, assembleLoad the physical load;
%   projectField solves their equation. applyMass and the other apply* entry
%   points contract local forms without assembling the global matrix. Test
%   functions are conjugated; action="adjoint" exchanges test/trial spaces.
%   Constraints contain sparse P and g0, with c=P*z+g0. reduceSystem applies
%   the affine lift; constrained actions use P alone. H2 clamping constrains
%   the boundary traces and keeps unconstrained normal-normal jets free.
%
%   Callbacks use X=d-by-nq-by-ne and return nv-by-nq-by-ne-by-nFields.
%   Derivative interpolation takes explicit Value/Gradient/Hessian jets.
%   evaluateField/Gradient/Hessian retain component axes before nq/ne/fields.
%   coordinateSystem="physical" evaluates points in explicitly selected
%   cells; outside="error" is the default and outside="nan" is explicit.
%
%   Existing DG application callbacks retain flat d-by-nPoints samples.
%   Their method layer assembles physical residuals then solves each cell's
%   actual mass. LDG/PDG retain the documented complementary traces, signed
%   jump penalty and Q=+grad(U); the elliptic DG operator is a diffusion
%   generator. These methods share the physical FEM kernels with CG.
%   Native D21 uses conservative div(A*u), taking each side's coefficient.
%   The retained compiled numeric cell-page backend instead uses cellwise
%   A_K*grad(u), with own-cell A_K on both traces; it does not resolve the
%   distributional coefficient jump. Compiled callbacks are conservative.
%   Uniform A agrees; discontinuous numeric/callback inputs are not asserted
%   interchangeable across those compatibility and physical protocols.
%
%   See also mdemat.common.fem.Space, mdemat.common.fem.element.LagrangeElement,
%   mdemat.common.fem.MassForm, mdemat.common.fem.StiffnessForm,
%   mdemat.common.fem.cellQuadrature,
%   mdemat.application.elliptic.solveConformingPoisson,
%   mdemat.application.elliptic.solveBiharmonic,
%   mdemat.application.elliptic.solveMixedPoisson,
%   mdemat.application.electromagnetic.solveCurlCurl.
arguments
    options.plot (1,1) logical = false
    options.outputDirectory (1,1) string = ""
    options.overwrite (1,1) logical = false
    options.smoke (1,1) logical = false
    options.research (1,1) struct = struct()
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite} = 0
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])} = "structured"
    options.resolution (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 1
end
% Research patches only the explicitly declared numerical controls.
options=bindFixtureOptions(options,options,struct(),{'resolution','meshSeed'});
if options.smoke,options.plot=false;options.outputDirectory="";end

% These families require simplices: structured means a regular triangular
% lattice, whereas unstructured independently perturbs its interior vertices.
perturbation=0;if options.meshType=="unstructured",perturbation=.08;end
mesh=mdemat.common.geometry.boxMesh([0,1,0,1],repmat(options.resolution,1,2), ...
    type="unstructured",seed=options.meshSeed,perturbation=perturbation);
scalar=@(X) 1+X(1,:,:).^2+2*X(2,:,:).^2;
cg=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("triangle",2));
[poisson,cgReport]=mdemat.application.elliptic.solveConformingPoisson(cg,-6,dirichlet=scalar);
exact=mdemat.common.fem.interpolateField(cg,scalar);
plate=mdemat.common.fem.Space(mesh,mdemat.common.fem.morleyElement());
jet=struct('Value',@(X) X(1,:,:).^2-X(2,:,:).^2, ...
    'Gradient',@(X) cat(1,2*X(1,:,:),-2*X(2,:,:)));
[biharmonic,plateReport]=mdemat.application.elliptic.solveBiharmonic(plate,0,value=jet);
flux=mdemat.common.fem.Space(mesh,mdemat.common.fem.raviartThomasElement("triangle",0));
pressure=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("triangle",0));
[mixed,mixedReport]=mdemat.application.elliptic.solveMixedPoisson(flux,pressure,0,pressure=@(X) 1+X(1,:,:)+2*X(2,:,:));
curlSpace=mdemat.common.fem.Space(mesh,mdemat.common.fem.nedelecFirstElement("triangle",0));
vector=@(X) cat(1,X(2,:,:),-X(1,:,:));
[curl,curlReport]=mdemat.application.electromagnetic.solveCurlCurl(curlSpace,@(X) 2*vector(X),alpha=2,tangential=vector);
dg=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("triangle",2));
problem=mdemat.application.elliptic.poissonProblem(-6,boundaryType="dirichlet", ...
    boundaryValue=@(X) 1+X(1,:).^2+2*X(2,:).^2);
[discontinuous,dgReport]=mdemat.application.elliptic.solvePoisson(problem,dg,method="ldg");
M=mdemat.common.fem.assembleMass(cg,coefficient=1+.25i);z=sin((1:cg.NGlobalDofs).')+1i*cos((1:cg.NGlobalDofs).');
adjoint=mdemat.common.fem.applyMass(cg,cg,z,coefficient=1+.25i,action="adjoint");
rule=mdemat.common.fem.cellQuadrature(cg,degree=6);
values=mdemat.common.fem.evaluateField(cg,poisson.U,rule.ReferenceCoordinates);
errors=struct('ConformingPoisson',norm(poisson.U-exact), ...
    'MorleyPlate',norm(biharmonic.U-mdemat.common.fem.interpolateField(plate,jet)), ...
    'MixedFlux',norm(mixed.Sigma-mdemat.common.fem.interpolateField(flux,[-1;-2])), ...
    'NedelecCurlCurl',norm(curl.U-mdemat.common.fem.interpolateField(curlSpace,vector)), ...
    'NativeDgPoisson',norm(discontinuous.U-mdemat.common.fem.interpolateField(dg,scalar)), ...
    'ComplexAdjoint',norm(adjoint-M'*z));
names=string(fieldnames(errors));coefficientError=cell2mat(struct2cell(errors));
diagnostics=table(names,coefficientError,'VariableNames',{'Problem','CoefficientError'});
diagnostics.Properties.UserData=struct('Scope','Coefficient exactness and matrix-adjoint consistency; not physical error norms or convergence rates');
result=struct('Version','1.0.0','Tables',struct('Diagnostics',diagnostics), ...
    'Manifest',struct(),'Visualization',[],'Errors',errors,'Coordinates',rule.Coordinates,'Values',values, ...
    'ConformingCoefficients',poisson.U,'PlateCoefficients',biharmonic.U, ...
    'FluxCoefficients',mixed.Sigma,'PressureCoefficients',mixed.U,'CurlCoefficients',curl.U, ...
    'DgCoefficients',discontinuous.U,'Reports',struct('CG',cgReport,'Plate',plateReport, ...
    'Mixed',mixedReport,'CurlCurl',curlReport,'DG',dgReport));
if options.plot
    plan=mdemat.common.fem.interiorSamplingPlan(cg,4,closedCells=true);
    samples=mdemat.common.fem.sampleField(cg,poisson.U,plan,valueLayout="fieldsFirst");
    field=mdemat.data.sample.fieldSamples(samples,coordinates=plan.Coordinates,connectivity=plan.Connectivity);
    graph=mesh.graphify();field.Mesh=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
    panel=struct('Mode','2d','Field','U','ComponentId',1,'DatasetIds',"CG");
    layout=struct('Name',"cgPoisson",'Size',[1,1],'Panels',panel);
    result.Visualization=mdemat.utils.visual.Visualizer(layout);
    result.Visualization.render(struct('CG',struct('Type','numeric','Data',struct('U',field))));
end
if strlength(options.outputDirectory)>0
    result.Manifest=mdemat.utils.io.writeTables(options.outputDirectory,result.Tables,prefix="unified_fem", ...
        metadata=struct('Version','1.0.0','Example','unifiedFiniteElementsExample', ...
        'MeshType',options.meshType,'MeshSeed',options.meshSeed,'CellTopology','triangle'), ...
        createDirectory=true,overwrite=options.overwrite);
end
result=mdemat.common.execution.exampleResult("fem","diagnostic",options.meshType, ...
    solution=struct('CG',poisson,'Plate',biharmonic,'Mixed',mixed,'CurlCurl',curl,'DG',discontinuous),tables=result.Tables,report=result.Reports,manifest=result.Manifest, ...
    visualization=result.Visualization,details=result);

end

function config=bindFixtureOptions(config,public,defaults,keys)
% Development-only policy adapters are not installed numerical APIs.
callerPath=path;guard=onCleanup(@()path(callerPath)); %#ok<NASGU>
addpath(fullfile(fileparts(mdemat.utils.environment.toolboxRoot()),'tests','helpers','methodDemos'));
config=methodsupport.studyConfig(config,methodsupport.exampleOptions(public),defaults,keys);
end
