function report=benchmarkUnifiedFem(options)
%BENCHMARKUNIFIEDFEM Reproducible scoped native FEM timings on real meshes.
% At least seven one-call wall times follow a warm-up, with rotated order.
% Complete applications validate physical quadrature norms and actual reports;
% every DG gradient column is measured as a separate physical component.
% Space construction uses an already-built topology; topology timings create
% a fresh mesh each time. HeldBytes counts named retained arrays/records,
% not process peak memory, allocator traffic, or unobserved temporaries.
arguments
    options.resolution (1,1) double {mustBeInteger,mustBePositive} = 2
    options.repetitions (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.repetitions,7)} = 7
    options.outputFile (1,1) string = ""
    options.verbose (1,1) logical = true
end
specs={"Lagrange","triangle",2;"Modal","hexahedron",2; ...
    "CrouzeixRaviart","triangle",1;"Bell","triangle",5; ...
    "RaviartThomas","tetrahedron",1;"RaviartThomas","hexahedron",1; ...
    "NedelecFirst","tetrahedron",1;"NedelecFirst","hexahedron",1};
stages=["TopologyFromFreshMesh","SpaceDofsWithWarmTopology","PhysicalTabulation", ...
    "MassAssembly","MatrixFreeMassAction","SparseMassAction","Interpolation","CompleteApplication"];
results=struct([]);
for caseId=1:size(specs,1)
    family=specs{caseId,1};type=specs{caseId,2};degree=specs{caseId,3};
    element=makeElement(family,type,degree);mesh=makeMesh(type,options.resolution);
    % These retained records are intentionally read by the WHOS storage probe.
    topology=mesh.topology();space=mdemat.common.fem.Space(mesh,element);dofMap=space.DofMap; %#ok<NASGU>
    [xi,~]=mdemat.common.fem.referenceRule(type,2*element.EmbeddedSuperdegree+2);
    tabulation=mdemat.common.fem.cellTabulation(space,xi); %#ok<NASGU> Retained for WHOS.
    matrix=mdemat.common.fem.assembleMass(space,space);
    input=reshape(sin(1:2*space.NGlobalDofs)+1i*cos((1:2*space.NGlobalDofs)/3),space.NGlobalDofs,2);
    output=mdemat.common.fem.applyMass(space,space,input);
    relative=norm(output-matrix*input,'fro')/max(1,norm(matrix*input,'fro'));
    assert(relative<3e-8,'mdemat:benchmark:FemAction','Mass assembly and matrix-free action disagree.');
    source=struct('Value',@(X)ones(element.ValueShape,size(X,2),size(X,3)), ...
        'Gradient',@(X)zeros(element.ValueShape,space.NDims,size(X,2),size(X,3)), ...
        'Hessian',@(X)zeros(element.ValueShape,space.NDims,space.NDims,size(X,2),size(X,3)));
    interpolation=mdemat.common.fem.interpolateField(space,source); %#ok<NASGU> Retained for WHOS.
    completed=completeApplication(space);
    assert(completed.RelativeError<3e-7,'mdemat:benchmark:FemApplication','The timed complete application failed its analytic oracle.');
    callbacks={@()freshTopology(type,options.resolution),@()mdemat.common.fem.Space(mesh,element), ...
        @()mdemat.common.fem.cellTabulation(space,xi),@()mdemat.common.fem.assembleMass(space,space), ...
        @()mdemat.common.fem.applyMass(space,space,input),@()matrix*input, ...
        @()mdemat.common.fem.interpolateField(space,source),@()completeApplication(space)};
    % Every measured operation runs once before the first recorded sample.
    for stage=1:numel(callbacks),callbacks{stage}();end
    raw=zeros(options.repetitions,numel(stages));order=zeros(size(raw));
    for repetition=1:options.repetitions
        selected=1+mod((0:numel(stages)-1)+repetition-1,numel(stages));order(repetition,:)=selected;
        for stage=selected
            % Retain the returned array until timing stops; WHOS scope is separate.
            timer=tic;value=callbacks{stage}();raw(repetition,stage)=toc(timer); %#ok<NASGU>
        end
    end
    retained=whos('topology','dofMap','xi','tabulation','matrix','input','output','interpolation','completed');
    names=string({retained.name});bytes=[retained.bytes];
    result=struct('Family',family,'CellType',type,'Degree',degree, ...
        'Cells',space.NMeshElements,'LocalDofs',space.NLocalDofs,'GlobalDofs',space.NGlobalDofs, ...
        'QuadraturePointsPerCell',size(xi,2),'MassNonzeros',nnz(matrix), ...
        'RawSeconds',raw,'MeasurementOrder',order,'MedianSeconds',median(raw,1), ...
        'MinimumSeconds',min(raw,[],1),'MaximumSeconds',max(raw,[],1), ...
        'StandardDeviationSeconds',std(raw,0,1),'MedianAbsoluteDeviationSeconds',median(abs(raw-median(raw,1)),1), ...
        'HeldNames',names,'HeldBytes',bytes,'HeldNamedBytes',sum(bytes), ...
        'MassActionRelativeError',relative,'ApplicationRelativeError',completed.RelativeError, ...
        'Application',completed.Application,'ApplicationErrors',completed.Errors, ...
        'ApplicationQuadratureDegree',completed.QuadratureDegree,'ApplicationResidual',completed.Execution.RelativeResidual);
    results=[results;result]; %#ok<AGROW>
    if options.verbose
        fprintf('%s/%s/%g: cells=%d local=%d global=%d\n',family,type,degree,space.NMeshElements,space.NLocalDofs,space.NGlobalDofs);
        for stage=1:numel(stages),fprintf('  %s median %.6gs\n',stages(stage),result.MedianSeconds(stage));end
    end
end
report=struct('SchemaVersion',1,'MATLAB',version,'Computer',computer, ...
    'GeneratedAt',string(datetime('now',TimeZone='UTC',Format="yyyy-MM-dd'T'HH:mm:ss'Z'")), ...
    'Hardware',struct('Architecture',string(computer('arch')),'ComputationThreads',maxNumCompThreads(), ...
    'ProcessorIdentifierEnvironment',string(getenv('PROCESSOR_IDENTIFIER')),'ProcessorCountEnvironment',string(getenv('NUMBER_OF_PROCESSORS'))), ...
    'Resolution',options.resolution,'Repetitions',options.repetitions,'Stages',stages,'Cases',results, ...
    'TimingScope',"One warmed public call per sample; stage order rotates per repetition. Fresh-mesh topology includes mesh construction; Space/DoF construction reuses mesh topology. CompleteApplication includes operator/load assembly, physical boundary constraints, solve, reconstruction and independent physical-quadrature analytic error checks; Modal uses the complete native DG PDG Poisson consumer. Interpolation receives an explicit analytic constant jet for derivative elements.", ...
    'StorageScope',"WHOS bytes for explicitly named retained numeric arrays and plain records. Counts are per variable, can include shared copy-on-write storage, and exclude handle internals, transient work arrays, allocator overhead and process memory.", ...
    'PeakMeasured',false,'TimingAssertion',false,'BaselineComparison',"No baseline or speedup claim; raw native measurements only.");
if strlength(options.outputFile)>0
    fid=fopen(options.outputFile,'w');assert(fid>=0,'mdemat:benchmark:FemOutput','Cannot write benchmark output.');
    guard=onCleanup(@()fclose(fid));fprintf(fid,'%s\n',jsonencode(report,PrettyPrint=true));clear guard
end
end

function output=completeApplication(space)
% Independently integrate the analytic physical fields on an overintegrated
% rule. All DG gradient columns become physical components before measuring.
d=space.NDims;degree=max(8,2*space.Element.EmbeddedSuperdegree+4);
rule=mdemat.common.fem.cellQuadrature(space,degree=degree);xi=rule.ReferenceCoordinates;X=rule.Coordinates;
errors=struct('ValueL2',NaN,'GradientL2',NaN,'HessianL2',NaN,'FluxL2',NaN,'DivergenceL2',NaN,'CurlL2',NaN);
output=struct();
switch space.Conformity
    case "L2"
        exact=@(points)sum(points.^2,1);
        problem=mdemat.application.elliptic.poissonProblem(-2*d,boundaryType="dirichlet",boundaryValue=exact);
        [solution,execution]=mdemat.application.elliptic.solvePoisson(problem,space,method="pdg");
        values=mdemat.common.fem.evaluateField(space,solution.U,xi);
        gradients=mdemat.common.fem.evaluateField(space,solution.Q,xi);
        physicalGradient=permute(gradients,[4,2,3,1]);
        [errors.ValueL2,valueRelative]=quadratureError(values,sum(X.^2,1),rule.Weights);
        [errors.GradientL2,gradientRelative]=quadratureError(physicalGradient,2*X,rule.Weights);
        relative=max(valueRelative,gradientRelative);application="Native modal DG PDG Poisson quadratic potential and every physical gradient component";
        output.GradientCoefficients=solution.Q;output.GradientValues=gradients;coefficients=solution.U;
    case "H1"
        [solution,execution]=mdemat.application.elliptic.solveConformingPoisson(space,0,dirichlet=1);
        coefficients=solution.Coefficients;application="Conforming Poisson with nonzero Dirichlet data";
    case "nonconformingH1"
        [solution,execution]=mdemat.application.elliptic.solveNonconformingPoisson(space,0,dirichlet=1);
        coefficients=solution.Coefficients;application="Crouzeix-Raviart Poisson with nonzero facet means";
    case {"H2","nonconformingH2"}
        [solution,execution]=mdemat.application.elliptic.solveBiharmonic(space,0,value=1,normalDerivative=0);
        coefficients=solution.Coefficients;application="Clamped biharmonic with nonzero value trace";
    case "Hdiv"
        pressure=mdemat.common.fem.Space(space.Mesh,mdemat.common.fem.modalElement(space.Element.CellType,space.Element.Degree));
        [solution,execution]=mdemat.application.elliptic.solveMixedPoisson(space,pressure,0,pressure=1);
        values=mdemat.common.fem.evaluateField(pressure,solution.PressureCoefficients,xi);
        flux=mdemat.common.fem.evaluateField(space,solution.FluxCoefficients,xi);
        divergence=mdemat.common.fem.evaluateDivergence(space,solution.FluxCoefficients,xi);
        [errors.ValueL2,pressureRelative]=quadratureError(values,ones(size(values)),rule.Weights);
        [errors.FluxL2,fluxRelative]=quadratureError(flux,zeros(size(flux)),rule.Weights);
        [errors.DivergenceL2,divergenceRelative]=quadratureError(divergence,zeros(size(divergence)),rule.Weights);
        relative=max([pressureRelative,fluxRelative,divergenceRelative]);coefficients=solution.FluxCoefficients;
        output.PressureCoefficients=solution.PressureCoefficients;output.FluxValues=flux;output.DivergenceValues=divergence;
        application="Mixed Poisson with nonzero weak pressure trace";
    case "Hcurl"
        [solution,execution]=mdemat.application.electromagnetic.solveCurlCurl(space,ones(d,1),tangential=ones(d,1));
        coefficients=solution.Coefficients;application="Positive-shift curl-curl with nonzero tangential moments";
    otherwise,error('mdemat:benchmark:FemConformity','No complete benchmark application for this conformity.');
end
if ~execution.Converged||~isfinite(execution.RelativeResidual)||execution.RelativeResidual>3e-7
    error('mdemat:benchmark:FemApplication','The timed application did not satisfy its actual residual/convergence report.');
end
if ~ismember(space.Conformity,["L2","Hdiv"])
    values=mdemat.common.fem.evaluateField(space,coefficients,xi);
    [errors.ValueL2,relative]=quadratureError(values,ones(size(values)),rule.Weights);
    if space.Conformity=="Hcurl"
        curl=mdemat.common.fem.evaluateCurl(space,coefficients,xi);
        [errors.CurlL2,curlRelative]=quadratureError(curl,zeros(size(curl)),rule.Weights);relative=max(relative,curlRelative);
    else
        gradient=mdemat.common.fem.evaluateGradient(space,coefficients,xi);
        [errors.GradientL2,gradientRelative]=quadratureError(gradient,zeros(size(gradient)),rule.Weights);relative=max(relative,gradientRelative);
        if ismember(space.Conformity,["H2","nonconformingH2"])
            hessian=mdemat.common.fem.evaluateHessian(space,coefficients,xi);
            [errors.HessianL2,hessianRelative]=quadratureError(hessian,zeros(size(hessian)),rule.Weights);relative=max(relative,hessianRelative);
        end
    end
end
output.Coefficients=coefficients;output.Values=values;output.RelativeError=relative;
output.Errors=errors;output.QuadratureDegree=degree;output.Execution=execution;output.Application=application;
end

function [absolute,relative]=quadratureError(actual,exact,weights)
nq=size(weights,2);ne=size(weights,3);nc=numel(actual)/(nq*ne);
error=mdemat.utils.analyze.weightedError(reshape(actual,nc,nq*ne),reshape(exact,nc,nq*ne),weights(:).');
absolute=error.L2;relative=absolute/max(1,error.ReferenceL2);
end

function topology=freshTopology(type,resolution)
mesh=makeMesh(type,resolution);topology=mesh.topology();
end
function element=makeElement(family,type,p)
switch family
    case "Lagrange",element=mdemat.common.fem.lagrangeElement(type,p);
    case "Modal",element=mdemat.common.fem.modalElement(type,p);
    case "CrouzeixRaviart",element=mdemat.common.fem.crouzeixRaviartElement(type);
    case "Bell",element=mdemat.common.fem.bellElement(type);
    case "RaviartThomas",element=mdemat.common.fem.raviartThomasElement(type,p);
    case "NedelecFirst",element=mdemat.common.fem.nedelecFirstElement(type,p);
end
end
function mesh=makeMesh(type,n)
axis=linspace(0,1,n+1).^1.3;
if type=="hexahedron",mesh=mdemat.data.mesh.Grid({axis,axis,axis});return;end
if type=="triangle"
    [x,y]=ndgrid(axis,axis);vertices=[x(:)+.2*y(:),y(:)];cells=zeros(2*n*n,3);row=0;
    for j=1:n
        for i=1:n
            a=i+(n+1)*(j-1);b=a+1;c=a+n+1;d=c+1;
            row=row+1;cells(row,:)=[a,b,c];row=row+1;cells(row,:)=[b,d,c];
        end
    end
else
    [x,y,z]=ndgrid(axis,axis,axis);vertices=[x(:)+.2*y(:),y(:)+.1*z(:),z(:)];
    cells=zeros(6*n^3,4);row=0;orders=perms(1:3);stride=[1,n+1,(n+1)^2];
    for k=1:n
        for j=1:n
            for i=1:n
                first=i+(n+1)*(j-1)+(n+1)^2*(k-1);
                for permutation=1:6
                    ids=first+[0,cumsum(stride(orders(permutation,:)))];
                    row=row+1;cells(row,:)=ids;
                end
            end
        end
    end
end
mesh=mdemat.data.mesh.Triangulation(vertices,cells);
end
