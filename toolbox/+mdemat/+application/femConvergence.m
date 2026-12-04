function report=femConvergence(options)
%FEMCONVERGENCE Actual PDE refinement tables and norm-scaled mixed stability.
%   R=femConvergence() runs the named smooth unit-domain manufactured problems
%   through the public application solvers. It is quiet and does not write.
%   R.Tables contains primitive Measurements/Summary tables for exact export
%   with utils.io.writeTables. Raw rows, qualified targets, errors, observed
%   orders, residuals, quadrature and solver tolerances also remain in R.
%
%   Both final intervals must reach the qualified theory order minus .25,
%   as specified by docs/fem-plan.md. Failed attempts are retained. Additional
%   refinement is bounded explicitly; no family is silently skipped.
%   levels3D=[] selects CG tetra levels [4,6,8], since the n=2,3 P1 meshes
%   are preasymptotic for the smooth sine problem. RT/N1 tetra controls retain
%   [2,3,4], avoiding unnecessary mixed eigensolve cost. A nonempty explicit
%   levels3D overrides either selection. Every case records resolved levels.
%   H1/H2 errors of nonconforming spaces are broken seminorms. N2 PDE L2
%   rates are measured without asserting interpolation superconvergence.
%
%   Mixed beta uses homogeneous normal-trace flux and physical zero-mean
%   pressure restrictions. beta^2 is the least generalized eigenvalue of
%   D*Hdiv^{-1}*D' relative to Mpressure, where
%   Hdiv=Mflux+D'*Mpressure^{-1}*D in the restricted bases. The finite
%   refinement lower bounds corroborate this pairing; they are not a proof
%   of inf-sup stability on every admissible mesh or domain.
arguments
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])} = "structured"
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite} = 0
    options.caseIds (1,:) string = strings(1,0)
    options.levels (1,:) double {mustBeInteger,mustBePositive,mustBeFinite} = [2,4,8]
    options.levels3D (1,:) double {mustBeInteger,mustBePositive,mustBeFinite} = []
    options.maxExtraRefinements (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite} = 2
    options.maxGlobalDofs (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 12000
    options.maxInfSupDofs (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 2500
    options.solverTolerance (1,1) double {mustBePositive,mustBeFinite} = 1e-11
    options.verbose (1,1) logical = false
    options.failOnFailure (1,1) logical = false
end
validateLevels(options.levels);
if ~isempty(options.levels3D),validateLevels(options.levels3D);end
catalog=caseCatalog();
assert(numel(catalog)==29,'mdemat:application:FemCatalog','The representative 29-case catalog changed; revise its acceptance scope explicitly.');
allIds=[catalog.Id];
if ~isempty(options.caseIds)
    if numel(unique(options.caseIds))~=numel(options.caseIds)||~all(ismember(options.caseIds,allIds))
        error('mdemat:application:FemCases','caseIds must contain unique supported case identifiers.');
    end
    [~,selection]=ismember(options.caseIds,allIds);catalog=catalog(selection);
end
excluded=struct('CaseId',{},'CellType',{},'Reason',{});
if options.meshType=="unstructured"
    supported=ismember([catalog.CellType],["interval","triangle","tetrahedron"]);
    if ~isempty(options.caseIds)&&any(~supported)
        error('mdemat:application:FemMeshCompatibility', ...
            'These explicitly selected element families require Cartesian cells: %s.',join([catalog(~supported).Id],', '));
    end
    for item=catalog(~supported)
        excluded(end+1)=struct('CaseId',item.Id,'CellType',item.CellType, ...
            'Reason',"This element family requires Cartesian cells; no simplicial substitute is made."); %#ok<AGROW>
    end
    catalog=catalog(supported);
end

measurements=repmat(emptyRow(),0,1);summaries=repmat(emptySummary(),0,1);cases=struct([]);
for index=1:numel(catalog)
    item=catalog(index);levels=options.levels*item.Multiplier;
    if item.NDims==3
        if ~isempty(options.levels3D)
            levels=options.levels3D;
        elseif item.Kind=="cg"
            levels=[4,6,8];
        else
            levels=[2,3,4];
        end
    end
    initialLevels=levels;
    target=caseTargets(item);rows=repmat(emptyRow(),0,1);extra=0;attempt=1;timer=tic;
    while attempt<=numel(levels)
        resolution=levels(attempt);row=emptyRow();row.CaseId=item.Id;row.Family=item.Family;row.CellType=item.CellType;
        row.Degree=item.Degree;row.Dimensions=item.NDims;row.Resolution=resolution;row.H=sqrt(item.NDims)/resolution;
        row.SolverTolerance=options.solverTolerance;row.Status="failed";step=tic;
        try
            row=runLevel(item,resolution,row,options);
        catch failure
            row.FailureIdentifier=string(failure.identifier);row.FailureMessage=string(getReport(failure,'extended','hyperlinks','off'));
        end
        row.Seconds=toc(step);rows(end+1,1)=row; %#ok<AGROW>
        rows=addRates(rows);[acceptable,reason]=assess(rows,target,item);
        if options.verbose,fprintf('%s %s n=%d dofs=%d L2=%g (%0.2fs)\n',upper(row.Status),item.Id,resolution,row.GlobalDofs,row.L2,row.Seconds);end
        if attempt==numel(levels)&&~acceptable&&extra<options.maxExtraRefinements&&all([rows.Status]=="passed")
            levels(end+1)=2*levels(end);extra=extra+1; %#ok<AGROW>
        end
        attempt=attempt+1;
    end
    summary=emptySummary();summary.CaseId=item.Id;summary.Family=item.Family;summary.CellType=item.CellType;
    summary.Degree=item.Degree;summary.Dimensions=item.NDims;summary.Levels=numel(rows);summary.ExtraRefinements=extra;
    summary.Status="failed";if acceptable,summary.Status="passed";end
    summary.Reason=reason;summary.Seconds=toc(timer);summary.FinalResolution=rows(end).Resolution;
    summary.FinalDofs=rows(end).GlobalDofs;summary.MinimumInfSupBeta=minFinite([rows.InfSupBeta]);
    names=errorNames();for j=1:numel(names),summary.("Final"+names(j))=rows(end).(names(j));summary.("Rate"+names(j))=rows(end).("Rate"+names(j));summary.("Target"+names(j))=target.(names(j));end
    summaries(end+1,1)=summary;measurements=[measurements;rows]; %#ok<AGROW>
    entry=struct('Id',item.Id,'Family',item.Family,'CellType',item.CellType,'Degree',item.Degree, ...
        'Dimensions',item.NDims,'Status',summary.Status,'Reason',reason,'Targets',target, ...
        'Theory',theoryQualification(item),'InitialResolutions',initialLevels,'ResolvedResolutions',[rows.Resolution], ...
        'Measurements',rows,'ExtraRefinements',extra,'Seconds',summary.Seconds);
    if isempty(cases),cases=entry;else,cases(end+1)=entry;end %#ok<AGROW>
end
passed=all([summaries.Status]=="passed");
report=struct('SchemaVersion',1,'MATLAB',version,'Computer',computer, ...
    'GeneratedAt',string(datetime('now',TimeZone='UTC',Format="yyyy-MM-dd'T'HH:mm:ss'Z'")), ...
    'MeshType',options.meshType,'MeshSeed',options.meshSeed,'SelectedCaseIds',[catalog.Id], ...
    'ExcludedCases',excluded,'Passed',passed,'CatalogCases',29,'SelectedCases',numel(cases),'CompleteCatalog',numel(cases)==29, ...
    'FullCatalogPassed',passed&&numel(cases)==29,'CompletedCases',numel(cases),'FailedCases',nnz([summaries.Status]=="failed"), ...
    'RateMargin',.25,'RequiredFinalIntervals',2,'Options',options, ...
    'Automatic3DLevels',struct('ConformingP1',[4,6,8],'RTandN1',[2,3,4]),'Cases',cases, ...
    'Measurements',measurements,'Summary',summaries, ...
    'NormDefinitions',struct('L2',"physical L2 norm",'H1',"broken gradient seminorm where applicable", ...
    'H2',"broken full-Hessian seminorm",'Hdiv',"sqrt(flux L2^2+div error^2)", ...
    'Hcurl',"sqrt(vector L2^2+curl error^2)"), ...
    'InfSupScope',"Homogeneous normal trace flux; physical zero-mean pressure; Hdiv/L2 generalized eigenproblem. Recorded positive refinement bounds corroborate the tested pair; no mesh-independent proof is claimed.");
report.Tables=struct('Measurements',struct2table(measurements),'Summary',struct2table(summaries));
if ~passed&&options.failOnFailure
    failed=find([summaries.Status]=="failed",1);error('mdemat:application:FemConvergence','%d cases failed; first %s: %s',report.FailedCases,summaries(failed).CaseId,summaries(failed).Reason);
end
end

function row=runLevel(item,n,row,opt)
try
[anticipatedDofs,anticipatedCells]=anticipatedSize(item,n);row.GlobalDofs=anticipatedDofs;row.MeshElements=anticipatedCells;
if anticipatedDofs>opt.maxGlobalDofs,error('mdemat:application:FemDofBudget','Case requires approximately %d dofs; explicit budget is %d.',anticipatedDofs,opt.maxGlobalDofs);end
mesh=makeMesh(item.CellType,n,opt.meshType,opt.meshSeed);
if opt.meshType=="unstructured"
    % Rates use the actual largest physical cell diameter on perturbed meshes.
    diameter=zeros(mesh.NElements,1);
    for a=1:size(mesh.Elements,2)
        for b=a+1:size(mesh.Elements,2)
            delta=mesh.Vertices(mesh.Elements(:,a),:)-mesh.Vertices(mesh.Elements(:,b),:);
            diameter=max(diameter,sqrt(sum(delta.^2,2)));
        end
    end
    row.H=max(diameter);
end
element=makeElement(item);space=mdemat.common.fem.Space(mesh,element);row.MeshElements=space.NMeshElements;
row.GlobalDofs=space.NGlobalDofs;row.PrimaryDofs=space.NGlobalDofs;row.LocalDofs=space.NLocalDofs;
row.Conformity=space.Conformity;row.DegreeConvention=element.DegreeConvention;row.EmbeddedSuperdegree=element.EmbeddedSuperdegree;row.ValueShape=element.ValueShape;
row.QuadratureDegree=max(12,2*element.EmbeddedSuperdegree+6);
if item.Kind=="plate",row.QuadratureDegree=max(16,row.QuadratureDegree);end
if row.GlobalDofs>opt.maxGlobalDofs,error('mdemat:application:FemDofBudget','Case requires %d dofs; explicit budget is %d.',row.GlobalDofs,opt.maxGlobalDofs);end
tol=opt.solverTolerance;ruleDegree=row.QuadratureDegree;
switch item.Kind
    case {"cg","cr"}
        force=@(X) item.NDims*pi^2*scalarSine(X);
        if item.Kind=="cg",[u,stats]=mdemat.application.elliptic.solveConformingPoisson(space,force,quadratureDegree=ruleDegree,tolerance=tol);
        else,[u,stats]=mdemat.application.elliptic.solveNonconformingPoisson(space,force,quadratureDegree=ruleDegree,tolerance=tol);end
        rule=mdemat.common.fem.cellQuadrature(space,degree=ruleDegree);X=rule.Coordinates;
        row.L2=physicalError(mdemat.common.fem.evaluateField(space,u.U,rule.ReferenceCoordinates),scalarSine(X),rule.Weights);
        row.H1=physicalError(mdemat.common.fem.evaluateGradient(space,u.U,rule.ReferenceCoordinates),scalarSineGradient(X),rule.Weights);
    case "beam"
        [u,stats]=mdemat.application.elliptic.solveBiharmonic(space,24,quadratureDegree=ruleDegree,tolerance=tol);
        rule=mdemat.common.fem.cellQuadrature(space,degree=ruleDegree);x=rule.Coordinates;
        row.L2=physicalError(mdemat.common.fem.evaluateField(space,u.U,rule.ReferenceCoordinates),x.^2.*(1-x).^2,rule.Weights);
        row.H1=physicalError(mdemat.common.fem.evaluateGradient(space,u.U,rule.ReferenceCoordinates),2*x-6*x.^2+4*x.^3,rule.Weights);
        row.H2=physicalError(mdemat.common.fem.evaluateHessian(space,u.U,rule.ReferenceCoordinates),2-12*x+12*x.^2,rule.Weights);
    case "plate"
        [u,stats]=mdemat.application.elliptic.solveBiharmonic(space,@plateForce,quadratureDegree=ruleDegree,tolerance=tol);
        rule=mdemat.common.fem.cellQuadrature(space,degree=ruleDegree);[v,g,H]=plateJet(rule.Coordinates);
        row.L2=physicalError(mdemat.common.fem.evaluateField(space,u.U,rule.ReferenceCoordinates),v,rule.Weights);
        row.H1=physicalError(mdemat.common.fem.evaluateGradient(space,u.U,rule.ReferenceCoordinates),g,rule.Weights);
        row.H2=physicalError(mdemat.common.fem.evaluateHessian(space,u.U,rule.ReferenceCoordinates),H,rule.Weights);
    case "mixed"
        p=item.Degree;if item.Family=="BDM",p=p-1;end
        pressure=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement(item.CellType,p));
        row.PrimaryDofs=pressure.NGlobalDofs;row.FluxDofs=space.NGlobalDofs;row.PressureDofs=pressure.NGlobalDofs;row.GlobalDofs=space.NGlobalDofs+pressure.NGlobalDofs;
        row.InfSupRegime="zero normal trace flux; physical zero-mean pressure";row.InterpolationQuadratureDegree=2*element.EmbeddedSuperdegree+4;
        if row.GlobalDofs>opt.maxGlobalDofs,error('mdemat:application:FemDofBudget','Mixed problem exceeds the explicit dof budget.');end
        [u,stats]=mdemat.application.elliptic.solveMixedPoisson(space,pressure,@(X)item.NDims*pi^2*scalarSine(X),quadratureDegree=ruleDegree,tolerance=tol);row.Residual=stats.RelativeResidual;
        rule=mdemat.common.fem.cellQuadrature(space,degree=ruleDegree);X=rule.Coordinates;exact=-scalarSineGradient(X);div=item.NDims*pi^2*scalarSine(X);
        row.FluxL2=physicalError(mdemat.common.fem.evaluateField(space,u.Sigma,rule.ReferenceCoordinates),exact,rule.Weights);row.L2=row.FluxL2;
        row.PressureL2=physicalError(mdemat.common.fem.evaluateField(pressure,u.U,rule.ReferenceCoordinates),scalarSine(X),rule.Weights);
        row.Divergence=physicalError(mdemat.common.fem.evaluateDivergence(space,u.Sigma,rule.ReferenceCoordinates),div,rule.Weights);
        row.Hdiv=hypot(row.FluxL2,row.Divergence);
        interpolation=mdemat.common.fem.interpolateField(space,@(X)-scalarSineGradient(X));
        row.InterpolationL2=physicalError(mdemat.common.fem.evaluateField(space,interpolation,rule.ReferenceCoordinates),exact,rule.Weights);
        row.InterpolationDivergence=physicalError(mdemat.common.fem.evaluateDivergence(space,interpolation,rule.ReferenceCoordinates),div,rule.Weights);
        [row.InfSupBeta,row.InfSupResidual,row.InfSupPressureDofs,row.InfSupFluxDofs]=mixedInfSup(space,pressure,opt.maxInfSupDofs,ruleDegree);
    case "curl"
        row.InterpolationQuadratureDegree=2*element.EmbeddedSuperdegree+4;
        forcing=@(X)(1+(item.NDims-1)*pi^2)*curlField(X);
        [u,stats]=mdemat.application.electromagnetic.solveCurlCurl(space,forcing,quadratureDegree=ruleDegree,tolerance=tol);
        rule=mdemat.common.fem.cellQuadrature(space,degree=ruleDegree);X=rule.Coordinates;
        row.L2=physicalError(mdemat.common.fem.evaluateField(space,u.U,rule.ReferenceCoordinates),curlField(X),rule.Weights);
        row.Curl=physicalError(mdemat.common.fem.evaluateCurl(space,u.U,rule.ReferenceCoordinates),exactCurl(X),rule.Weights);row.Hcurl=hypot(row.L2,row.Curl);
        interpolation=mdemat.common.fem.interpolateField(space,@curlField);
        row.InterpolationL2=physicalError(mdemat.common.fem.evaluateField(space,interpolation,rule.ReferenceCoordinates),curlField(X),rule.Weights);
        row.InterpolationCurl=physicalError(mdemat.common.fem.evaluateCurl(space,interpolation,rule.ReferenceCoordinates),exactCurl(X),rule.Weights);
end
if ~stats.Converged,error('mdemat:application:FemLinearSolve','The actual application did not converge.');end
row.Residual=stats.RelativeResidual;row.Status="passed";
catch failure
    row.Status="failed";row.FailureIdentifier=string(failure.identifier);row.FailureMessage=string(getReport(failure,'extended','hyperlinks','off'));
end
end

function [beta,residual,np,nv]=mixedInfSup(flux,pressure,maxDofs,degree)
% Restrict homogeneous normal flux and the actual physical pressure mean.
facets=find(flux.Topology.Facets.IsBoundary).';cf=mdemat.common.fem.normalTraceConstraints(flux,facets,0);
mean=pressure.integrationWeights().';cp=mdemat.common.fem.internal.makeConstraints(pressure,sparse(mean),0,1e-12);
P=cf.P;Q=cp.P;np=size(Q,2);nv=size(P,2);
if np<1||nv<np,error('mdemat:application:FemInfSupRank','The restricted pair has invalid dimensions.');end
if np>maxDofs,error('mdemat:application:FemInfSupBudget','Restricted pressure dimension %d exceeds explicit eigensolve budget %d.',np,maxDofs);end
Mv=P'*mdemat.common.fem.assembleMass(flux,quadratureDegree=degree)*P;
Mp=Q'*mdemat.common.fem.assembleMass(pressure,quadratureDegree=degree)*Q;
D=Q'*mdemat.common.fem.assembleDivergence(pressure,flux,quadratureDegree=degree)*P;
H=Mv+D'*(Mp\D);H=(H+H')/2;Mp=(Mp+Mp')/2;
[~,flagH]=chol(H);[~,flagP]=chol(Mp);
if flagH||flagP,error('mdemat:application:FemInfSupMetric','Restricted Hdiv and pressure metrics must be positive definite.');end
factor=decomposition(H,'chol');
if np<=200
    S=D*(factor\D');S=(S+S')/2;[V,E]=eig(full(S),full(Mp),'vector');[lambda,j]=min(real(E));v=V(:,j);
else
    settings=struct('issym',true,'isreal',true,'tol',1e-9,'maxit',500,'v0',ones(np,1));
    [v,E,flag]=eigs(@(x)D*(factor\(D'*x)),np,Mp,1,'smallestreal',settings);lambda=real(E(1));
    if flag,error('mdemat:application:FemInfSupEigen','Generalized smallest eigenvalue did not converge.');end
end
lhs=D*(factor\(D'*v));rhs=lambda*(Mp*v);residual=norm(lhs-rhs)/max([norm(lhs),norm(rhs),realmin]);
if ~isfinite(lambda)||lambda<=0||residual>1e-7,error('mdemat:application:FemInfSupEigen','A positive resolved norm-scaled inf-sup eigenvalue is required.');end
beta=sqrt(lambda);
end

function rows=addRates(rows)
names=errorNames();
for j=1:numel(names)
    key=names(j);if numel(rows)<2,continue;end
    a=rows(end-1).(key);b=rows(end).(key);
    if isfinite(a)&&isfinite(b)&&a>0&&b>0
        rate=mdemat.utils.analyze.convergenceRates([rows(end-1).H,rows(end).H],[a;b]);rows(end).("Rate"+key)=rate.LocalRates;
    end
end
end
function [ok,reason]=assess(rows,target,item)
ok=false;reason="At least three successful refinement levels are required.";
if numel(rows)<3,return;end
if any([rows.Status]~="passed"),reason="One or more level solves/evaluations failed; see retained failure diagnostics.";return;end
names=errorNames();issues=strings(1,0);
for j=1:numel(names)
    key=names(j);expected=target.(key);if ~isfinite(expected),continue;end
    rates=[rows(end-1).("Rate"+key),rows(end).("Rate"+key)];
    if any(~isfinite(rates))||any(rates<expected-.25)
        issues(end+1)=sprintf('%s final rates [%g %g] require >=%g',key,rates,expected-.25); %#ok<AGROW>
    end
end
if item.Kind=="mixed"
    beta=[rows.InfSupBeta];if any(~isfinite(beta))||min(beta)<=.1||beta(end)<.5*beta(1)
        issues(end+1)="Observed restricted norm-scaled inf-sup bounds are not positive and stable over these refinements.";
    end
end
ok=isempty(issues);if ok,reason="Both final refinement intervals meet the qualified targets; measured mixed bounds remain positive where applicable.";else,reason=join(issues,"; ");end
end

function items=caseCatalog()
items=struct('Id',{},'Kind',{},'Family',{},'CellType',{},'Degree',{},'NDims',{},'Multiplier',{});
for type=["triangle","quadrilateral"],for p=1:4,add("cg_"+type+"_p"+p,"cg","Lagrange",type,p,2,1);end;end
add("cr_triangle","cr","CR","triangle",1,2,2);add("hermite_interval","beam","Hermite","interval",3,1,2);
add("morley_triangle","plate","Morley","triangle",2,2,1);add("bell_triangle","plate","Bell","triangle",5,2,1);
add("argyris_triangle","plate","Argyris","triangle",5,2,1);add("bfs_quadrilateral","plate","BFS","quadrilateral",3,2,1);
for type=["triangle","quadrilateral"],for k=0:1,add("rt_"+type+"_k"+k,"mixed","RT",type,k,2,1);end;end
for p=1:2,add("bdm_triangle_p"+p,"mixed","BDM","triangle",p,2,1);end
for type=["triangle","quadrilateral"],for k=0:1,add("n1_"+type+"_k"+k,"curl","N1",type,k,2,1);end;end
for p=1:2,add("n2_triangle_p"+p,"curl","N2","triangle",p,2,1);end
add("cg_tetrahedron_p1","cg","Lagrange","tetrahedron",1,3,1);add("rt_tetrahedron_k0","mixed","RT","tetrahedron",0,3,1);
add("n1_tetrahedron_k0","curl","N1","tetrahedron",0,3,1);
    function add(id,kind,family,type,p,d,multiplier)
        items(end+1)=struct('Id',id,'Kind',kind,'Family',family,'CellType',type,'Degree',p,'NDims',d,'Multiplier',multiplier);
    end
end
function element=makeElement(item)
switch item.Family
    case "Lagrange",element=mdemat.common.fem.lagrangeElement(item.CellType,item.Degree);
    case "CR",element=mdemat.common.fem.crouzeixRaviartElement(item.CellType);
    case "Hermite",element=mdemat.common.fem.hermiteElement("interval");
    case "Morley",element=mdemat.common.fem.morleyElement();
    case "Bell",element=mdemat.common.fem.bellElement();
    case "Argyris",element=mdemat.common.fem.argyrisElement();
    case "BFS",element=mdemat.common.fem.bognerFoxSchmitElement();
    case "RT",element=mdemat.common.fem.raviartThomasElement(item.CellType,item.Degree);
    case "BDM",element=mdemat.common.fem.brezziDouglasMariniElement(item.CellType,item.Degree);
    case "N1",element=mdemat.common.fem.nedelecFirstElement(item.CellType,item.Degree);
    case "N2",element=mdemat.common.fem.nedelecSecondElement(item.CellType,item.Degree);
end
end
function target=caseTargets(item)
target=struct();names=errorNames();for j=1:numel(names),target.(names(j))=NaN;end
p=item.Degree;
switch item.Kind
    case {"cg","cr"},target.L2=p+1;target.H1=p;
    case "beam",target.L2=4;target.H1=3;target.H2=2;
    case "plate"
        switch item.Family,case "Morley",q=[2,2,1];case "Bell",q=[5,4,3];case "Argyris",q=[6,5,4];case "BFS",q=[4,3,2];end
        target.L2=q(1);target.H1=q(2);target.H2=q(3);
    case "mixed"
        if item.Family=="RT",v=p+1;s=p+1;else,v=p+1;s=p;end
        target.FluxL2=v;target.PressureL2=s;target.Divergence=s;target.Hdiv=s;target.InterpolationL2=v;target.InterpolationDivergence=s;
    case "curl"
        if item.Family=="N1",q=p+1;target.L2=q;else,q=p;end
        target.Curl=q;target.Hcurl=q;target.InterpolationCurl=q;target.InterpolationL2=p+1;
end
end
function text=theoryQualification(item)
text="Smooth manufactured solution on a shape-regular affine unit domain; physical quadrature and linear tolerances must resolve both final intervals. H1/H2 errors are broken seminorms for nonconforming families. Targets follow docs/design/fem-elements.md E5 and docs/fem-plan.md; finite observations are not a general theorem.";
if item.Family=="N2",text=text+" N2 PDE H(curl) order p is required; PDE L2 is measured without assuming interpolation's p+1 order. Interpolation is assessed separately.";end
if item.Kind=="mixed",text=text+" Pressure error is the actual unpostprocessed mixed solution. Inf-sup is a separate homogeneous-flux/zero-mean companion-pair test with physical norms.";end
end
function names=errorNames()
names=["L2","H1","H2","FluxL2","PressureL2","Divergence","Curl","Hdiv","Hcurl","InterpolationL2","InterpolationDivergence","InterpolationCurl"];
end
function row=emptyRow()
row=struct('CaseId',"",'Family',"",'CellType',"",'Degree',NaN,'Dimensions',NaN, ...
    'Resolution',NaN,'H',NaN,'MeshElements',NaN,'GlobalDofs',NaN,'PrimaryDofs',NaN, ...
    'LocalDofs',NaN,'FluxDofs',NaN,'PressureDofs',NaN,'Conformity',"",'DegreeConvention',"",'EmbeddedSuperdegree',NaN,'ValueShape',NaN, ...
    'InterpolationQuadratureDegree',NaN,'InfSupRegime',"",'QuadratureDegree',NaN,'SolverTolerance',NaN,'Residual',NaN,'InfSupBeta',NaN, ...
    'InfSupResidual',NaN,'InfSupPressureDofs',NaN,'InfSupFluxDofs',NaN,'Seconds',NaN, ...
    'Status',"",'FailureIdentifier',"",'FailureMessage',"");
names=errorNames();for j=1:numel(names),row.(names(j))=NaN;row.("Rate"+names(j))=NaN;end
end
function row=emptySummary()
row=struct('CaseId',"",'Family',"",'CellType',"",'Degree',NaN,'Dimensions',NaN, ...
    'Levels',NaN,'ExtraRefinements',NaN,'FinalResolution',NaN,'FinalDofs',NaN, ...
    'MinimumInfSupBeta',NaN,'Status',"",'Reason',"",'Seconds',NaN);
names=errorNames();for j=1:numel(names),row.("Final"+names(j))=NaN;row.("Rate"+names(j))=NaN;row.("Target"+names(j))=NaN;end
end
function validateLevels(levels)
if numel(levels)<3||any(diff(levels)<=0),error('mdemat:application:FemLevels','At least three strictly increasing positive resolutions are required.');end
end
function value=minFinite(values)
values=values(isfinite(values));value=NaN;if ~isempty(values),value=min(values);end
end
function value=physicalError(actual,exact,weights)
nq=size(weights,2);ne=size(weights,3);nc=numel(actual)/(nq*ne);
a=reshape(actual,nc,nq*ne);b=reshape(exact,nc,nq*ne);norms=mdemat.utils.analyze.weightedError(a,b,weights(:).');value=norms.L2;
end
function value=scalarSine(X)
value=prod(sin(pi*X),1);
end
function G=scalarSineGradient(X)
d=size(X,1);G=zeros(size(X));
for j=1:d
    value=pi*cos(pi*X(j,:,:));
    for k=setdiff(1:d,j)
        value=value.*sin(pi*X(k,:,:));
    end
    G(j,:,:)=value;
end
end
function v=curlField(X)
if size(X,1)==2,v=cat(1,sin(pi*X(2,:,:)),sin(pi*X(1,:,:)));
else,v=cat(1,sin(pi*X(2,:,:)).*sin(pi*X(3,:,:)),0*X(1,:,:),0*X(1,:,:));end
end
function v=exactCurl(X)
if size(X,1)==2,v=pi*(cos(pi*X(1,:,:))-cos(pi*X(2,:,:)));
else,v=cat(1,0*X(1,:,:),pi*sin(pi*X(2,:,:)).*cos(pi*X(3,:,:)),-pi*cos(pi*X(2,:,:)).*sin(pi*X(3,:,:)));end
end
function [v,g,H]=plateJet(X)
x=X(1,:,:);y=X(2,:,:);a=x.^2.*(1-x).^2;b=y.^2.*(1-y).^2;
ap=2*x-6*x.^2+4*x.^3;bp=2*y-6*y.^2+4*y.^3;app=2-12*x+12*x.^2;bpp=2-12*y+12*y.^2;
v=a.*b;g=cat(1,ap.*b,a.*bp);nq=size(X,2);ne=size(X,3);H=zeros(2,2,nq,ne);
H(1,1,:,:)=reshape(app.*b,1,1,nq,ne);H(1,2,:,:)=reshape(ap.*bp,1,1,nq,ne);H(2,1,:,:)=H(1,2,:,:);H(2,2,:,:)=reshape(a.*bpp,1,1,nq,ne);
end
function f=plateForce(X)
x=X(1,:,:);y=X(2,:,:);f=24*(x.^2.*(1-x).^2+y.^2.*(1-y).^2)+2*(2-12*x+12*x.^2).*(2-12*y+12*y.^2);
end
function mesh=makeMesh(type,n,meshType,seed)
% Structured simplex families retain the original unperturbed lattice;
% unstructured families use independent affine simplex vertex coordinates.
if meshType=="unstructured"
    dimensions=1;if type=="triangle",dimensions=2;elseif type=="tetrahedron",dimensions=3;end
    mesh=mdemat.common.geometry.boxMesh(repmat([0,1],1,dimensions),repmat(n,1,dimensions), ...
        type="unstructured",seed=seed);
    return
end
if type=="interval",mesh=mdemat.data.mesh.Grid.uniform([0,1],n);return;end
if type=="quadrilateral",mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1],[n,n]);return;end
if type=="triangle"
    [x,y]=ndgrid(linspace(0,1,n+1));V=[x(:),y(:)];C=zeros(2*n*n,3);j=0;
    for b=1:n,for a=1:n,lo=a+(b-1)*(n+1);j=j+1;C(j,:)=[lo,lo+1,lo+n+2];j=j+1;C(j,:)=[lo,lo+n+2,lo+n+1];end;end
else
    [x,y,z]=ndgrid(linspace(0,1,n+1));V=[x(:),y(:),z(:)];C=zeros(6*n^3,4);order=perms(1:3);stride=[1,n+1,(n+1)^2];j=0;
    for c=1:n
        for b=1:n
            for a=1:n
                lo=a+(b-1)*(n+1)+(c-1)*(n+1)^2;
                for k=1:6
                    steps=cumsum([0,stride(order(k,:))]);j=j+1;C(j,:)=lo+steps;
                end
            end
        end
    end
end
mesh=mdemat.data.mesh.Triangulation(V,C);
end

function [dofs,cells]=anticipatedSize(item,n)
% Exact dimensions on this fixed regular-mesh catalog, before mesh allocation.
p=item.Degree;
if item.CellType=="interval",cells=n;dofs=2*(n+1);return;end
if item.CellType=="tetrahedron"
    cells=6*n^3;
    switch item.Kind
        case "cg",dofs=(n+1)^3;
        case "mixed",dofs=18*n^3+6*n^2;
        case "curl",dofs=7*n^3+9*n^2+3*n;
    end
    return
end
if item.CellType=="quadrilateral"
    cells=n^2;
    switch item.Kind
        case "cg",dofs=(n*p+1)^2;
        case "plate",dofs=4*(n+1)^2;
        otherwise
            dofs=2*(p+1)*n*(n+1)+2*p*(p+1)*n^2;
            if item.Kind=="mixed",dofs=dofs+(p+1)^2*n^2;end
    end
else
    cells=2*n^2;edges=3*n^2+2*n;
    switch item.Kind
        case "cg",dofs=(n*p+1)^2;
        case "cr",dofs=edges;
        case "plate"
            if item.Family=="Morley"
                dofs=(n+1)^2+edges;
            elseif item.Family=="Bell"
                dofs=6*(n+1)^2;
            else
                dofs=6*(n+1)^2+edges;
            end
        otherwise
            if ismember(item.Family,["RT","N1"])
                dofs=(p+1)*edges+p*(p+1)*cells;
                pressure=(p+1)*(p+2)/2*cells;
            else
                dofs=(p+1)*edges+(p-1)*(p+1)*cells;pressure=p*(p+1)/2*cells;
            end
            if item.Kind=="mixed",dofs=dofs+pressure;end
    end
end
end
