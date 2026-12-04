function report=verifyFemFamilies(options)
%VERIFYFEMFAMILIES Execute every mandatory family/cell/order on real meshes.
% The 76 ledger cases are mandatory. Failures are collected, reported and
% (by default) raised after the full matrix. No unsupported case is skipped.
% Each case uses two affine cells and independent physical polynomial data,
% checks the actual canonical dual/assembly/action/trace/constraint paths,
% and restores a complete Space record before repeating evaluation.
arguments
    options.outputFile (1,1) string = ""
    options.failOnFailure (1,1) logical = true
    options.verbose (1,1) logical = true
    options.tolerance (1,1) double {mustBePositive} = 3e-7
end
root=fileparts(fileparts(mfilename('fullpath')));
ledger=readtable(fullfile(root,'docs','fem-elements.csv'),TextType="string",VariableNamingRule="preserve");
cases=struct('Family',{},'CellType',{},'Degree',{},'ExpectedDofs',{},'ActualDofs',{}, ...
    'Status',{},'Variants',{},'Seconds',{},'FailureIdentifier',{},'FailureMessage',{});
for row=1:height(ledger)
    orders=str2double(split(ledger.Orders(row),';'));
    for degree=reshape(orders,1,[])
        family=ledger.Family(row);type=ledger.CellType(row);
        result=struct('Family',family,'CellType',type,'Degree',degree, ...
            'ExpectedDofs',expectedDimension(family,type,degree),'ActualDofs',NaN, ...
            'Status',"failed",'Variants',struct([]),'Seconds',0, ...
            'FailureIdentifier',"",'FailureMessage',"");
        timer=tic;
        try
            variants="default";
            if family=="Discontinuous",variants=["modal","nodal"];end
            for variant=variants
                metrics=verifyCase(family,type,degree,variant,options.tolerance);
                result.Variants=[result.Variants;metrics];
                result.ActualDofs=metrics.LocalDofs;
            end
            result.Status="passed";
        catch exception
            result.FailureIdentifier=string(exception.identifier);
            result.FailureMessage=string(getReport(exception,'extended','hyperlinks','off'));
        end
        result.Seconds=toc(timer);cases(end+1)=result; %#ok<AGROW>
        if options.verbose
            fprintf('%s %s/%s/%g (%.3fs)\n',upper(result.Status),family,type,degree,result.Seconds);
            if result.Status=="failed",fprintf('%s\n',result.FailureMessage);end
        end
    end
end
assert(numel(cases)==76,'mdemat:verify:FemLedger','The required ledger changed; explicitly revise this acceptance matrix.');
failed=find([cases.Status]=="failed");
report=struct('SchemaVersion',1,'MATLAB',version,'Computer',computer, ...
    'GeneratedAt',string(datetime('now',TimeZone='UTC',Format="yyyy-MM-dd'T'HH:mm:ss'Z'")), ...
    'RequiredCases',76,'CompletedCases',numel(cases),'Passed',isempty(failed), ...
    'PassedCases',numel(cases)-numel(failed), ...
    'FailedCases',numel(failed),'Tolerance',options.tolerance,'Cases',cases, ...
    'Scope',"Real affine two-cell meshes; physical polynomial data, full dual/assembly/action/trace/constraint/record bridge. This harness is separate from PDE convergence and performance evidence.");
if strlength(options.outputFile)>0
    fid=fopen(options.outputFile,'w');assert(fid>=0,'mdemat:verify:FemOutput','Cannot write acceptance output.');
    guard=onCleanup(@()fclose(fid));fprintf(fid,'%s\n',jsonencode(report,PrettyPrint=true));clear guard
end
if ~isempty(failed)&&options.failOnFailure
    error('mdemat:verify:FemFamilies','%d of 76 required family/cell/order cases failed. First: %s/%s/%g: %s', ...
        numel(failed),cases(failed(1)).Family,cases(failed(1)).CellType,cases(failed(1)).Degree,cases(failed(1)).FailureIdentifier);
end
end

function metrics=verifyCase(family,type,p,variant,tolerance)
element=makeElement(family,type,p,variant);mesh=makeMesh(type);space=mdemat.common.fem.Space(mesh,element);
n=expectedDimension(family,type,p);require(space.NLocalDofs==n,'Local dimension disagrees with the independent family formula.');
r=element.Recipe;nc=size(r.Coefficients,3);candidateRank=rank(reshape(r.Coefficients,[],nc));
require(candidateRank==nc,'The candidate polynomial columns are dependent.');
if family=="Bell",require(nc==21&&n==18,'Bell must use a constrained 21-to-18 construction.');
else,require(nc==n,'The polynomial candidate dimension disagrees with the dual count.');end
[E,C]=physicalFields(family,type,p);fieldRank=rank(reshape(C,[],size(C,3)));
if family=="Bell",require(fieldRank==15,'Bell complete P4 oracle must have dimension 15.');
else,require(fieldRank==n,'The independent physical polynomial fields do not span the expected local space.');end
jet=struct('Value',@(X)polynomials(E,C,X,0),'Gradient',@(X)polynomials(E,C,X,1), ...
    'Hessian',@(X)polynomials(E,C,X,2));
c=mdemat.common.fem.interpolateField(space,jet);
xi=points(space.NDims,any(type==["quadrilateral","hexahedron"]));
valueError=0;gradientError=0;hessianError=0;dualError=0;bellError=0;
for cell=1:space.NMeshElements
    g=space.cellGeometry(cell);X=reshape(g.Origin+g.Jacobian*xi,space.NDims,size(xi,2),1);
    numerical=mdemat.common.fem.evaluateField(space,c,xi,elements=cell);
    valueError=max(valueError,relative(numerical,jet.Value(X)));
    numerical=mdemat.common.fem.evaluateGradient(space,c,xi,elements=cell);
    gradientError=max(gradientError,relative(numerical,jet.Gradient(X)));
    if r.ValueShape==1
        numerical=mdemat.common.fem.evaluateHessian(space,c,xi,elements=cell);
        expected=reshape(jet.Hessian(X),space.NDims,space.NDims,size(xi,2),1,[]);
        hessianError=max(hessianError,relative(numerical,expected));
    end
    [D,A]=mdemat.common.fem.elementDualMatrix(r,g);T=mdemat.common.fem.elementBasisTransform(r,g);
    dualError=max(dualError,norm(D*T-eye(n),inf));
    if ~isempty(A),bellError=max(bellError,norm(A*T,inf)/max(1,norm(A,inf)*norm(T,inf)));end
end
require(max([valueError,gradientError,hessianError,dualError,bellError])<tolerance,'Physical polynomial/derivative/dual reproduction failed.');
M=mdemat.common.fem.assembleMass(space,space);
x=reshape(sin(1:2*space.NGlobalDofs)+1i*cos((1:2*space.NGlobalDofs)/3),space.NGlobalDofs,2);
y=mdemat.common.fem.applyMass(space,space,x);actionError=relative(y,M*x);
yAdjoint=mdemat.common.fem.applyMass(space,space,x,action="adjoint");adjointError=relative(yAdjoint,M'*x);
hermitianError=relative(M,M');[~,positiveFlag]=chol(M);
require(max([actionError,adjointError,hermitianError])<tolerance&&positiveFlag==0,'Assembled mass/action/adjoint/positivity failed.');
load=mdemat.common.fem.assembleLoad(space,jet.Value);loadError=relative(load,M*c);
expectedGram=independentGram(space,E,C,max(6,p+3));gramError=relative(c'*M*c,expectedGram);
require(max(loadError,gramError)<tolerance,'Physical mass/load disagrees with independent polynomial quadrature.');
[traceKind,traceError]=checkSharedTrace(space,x(:,1));
require(traceError<tolerance,'Shared physical trace or nonconforming moment continuity failed.');
[constraintKind,constraintError]=checkConstraints(space,c,jet);
require(constraintError<tolerance,'Polynomial field violates its prescribed physical trace constraints.');
record=mdemat.common.fem.describeSpace(space);restored=mdemat.common.fem.restoreSpace(record);
require(isequal(space.DofMap,restored.DofMap)&&isequal(space.Element.Recipe,restored.Element.Recipe),'Record restoration changed recipe or canonical numbering.');
roundtripError=relative(mdemat.common.fem.evaluateField(restored,c,xi),mdemat.common.fem.evaluateField(space,c,xi));
require(roundtripError<tolerance,'Record restoration changed physical values.');
metrics=struct('Variant',variant,'Cells',space.NMeshElements,'LocalDofs',n,'GlobalDofs',space.NGlobalDofs, ...
    'CandidateRank',candidateRank,'IndependentFieldRank',fieldRank,'ValueError',valueError, ...
    'GradientError',gradientError,'HessianError',hessianError,'DualError',dualError,'BellConstraintError',bellError, ...
    'MassActionError',actionError,'MassAdjointError',adjointError,'MassHermitianError',hermitianError, ...
    'PolynomialLoadError',loadError,'IndependentGramError',gramError,'TraceKind',traceKind,'TraceError',traceError, ...
    'ConstraintKind',constraintKind,'ConstraintError',constraintError,'RoundtripError',roundtripError);
end

function [kind,residual]=checkSharedTrace(space,c)
kind=space.Conformity;residual=0;if kind=="L2",kind="cellLocalNoSharedTrace";return;end
f=space.Topology.Facets;shared=find(~f.IsBoundary);
require(~isempty(shared),'The real acceptance mesh must contain a shared facet.');
for fid=reshape(shared,1,[])
    e=f.Cells(fid,:);g1=space.cellGeometry(e(1));g2=space.cellGeometry(e(2));ent=g1.Entities{space.NDims}{f.LocalFaces(fid,1)};
    [X,w]=entitySamples(ent,6);xi1=g1.Jacobian\(X-g1.Origin);xi2=g2.Jacobian\(X-g2.Origin);
    v1=reshape(mdemat.common.fem.evaluateField(space,c,xi1,elements=e(1)),space.Element.ValueShape,[]);
    v2=reshape(mdemat.common.fem.evaluateField(space,c,xi2,elements=e(2)),space.Element.ValueShape,[]);
    switch space.Conformity
        case "Hdiv",residual=max(residual,relative(ent.Normal.'*v1,ent.Normal.'*v2));
        case "Hcurl",residual=max(residual,relative(ent.TangentFrame.'*v1,ent.TangentFrame.'*v2));
        case "nonconformingH1",residual=max(residual,relative(v1*w(:),v2*w(:)));
        case "nonconformingH2"
            endpoints=ent.Vertices;z1=g1.Jacobian\(endpoints-g1.Origin);z2=g2.Jacobian\(endpoints-g2.Origin);
            residual=max(residual,relative(mdemat.common.fem.evaluateField(space,c,z1,elements=e(1)),mdemat.common.fem.evaluateField(space,c,z2,elements=e(2))));
            G1=reshape(mdemat.common.fem.evaluateGradient(space,c,xi1,elements=e(1)),space.NDims,[]);
            G2=reshape(mdemat.common.fem.evaluateGradient(space,c,xi2,elements=e(2)),space.NDims,[]);
            residual=max(residual,relative(ent.Normal.'*G1*w(:),ent.Normal.'*G2*w(:)));
        otherwise
            residual=max(residual,relative(v1,v2));
            if space.Conformity=="H2"
                residual=max(residual,relative(mdemat.common.fem.evaluateGradient(space,c,xi1,elements=e(1)),mdemat.common.fem.evaluateGradient(space,c,xi2,elements=e(2))));
            end
    end
end
end

function [kind,residual]=checkConstraints(space,c,jet)
kind=space.Conformity;residual=0;f=space.Topology.Facets;boundary=reshape(find(f.IsBoundary),1,[]);
switch space.Conformity
    case "L2",kind="cellLocalNoEssentialTrace";return
    case {"H1","nonconformingH1"},bc=mdemat.common.fem.dirichletConstraints(space,boundary,jet.Value);
    case {"H2","nonconformingH2"},bc=mdemat.common.fem.clampedConstraints(space,boundary,jet);
    case "Hcurl",bc=mdemat.common.fem.tangentialTraceConstraints(space,boundary,jet.Value);
    case "Hdiv"
        for fid=boundary
            normal=f.Normals(:,fid);
            flux=@(X)sum(reshape(normal,[],1,1,1).*jet.Value(X),1);
            bc=mdemat.common.fem.normalTraceConstraints(space,fid,flux);
            residual=max(residual,relative(bc.Matrix*c,bc.Values));
        end
        return
    otherwise,error('mdemat:verify:FemConformity','An explicit trace constraint check is required for %s.',space.Conformity);
end
residual=relative(bc.Matrix*c,bc.Values);
require(norm(bc.Matrix*bc.P,inf)<3e-7&&relative(bc.Matrix*bc.g0,bc.Values)<3e-7,'Affine trace lifting does not satisfy its own physical rows.');
end

function gram=independentGram(space,E,C,n)
gram=zeros(size(C,3));d=space.NDims;tensor=any(space.Element.CellType==["interval","quadrilateral","hexahedron"]);
[xi,w]=independentRule(d,n,tensor);
for cell=1:space.NMeshElements
    g=space.cellGeometry(cell);F=polynomials(E,C,reshape(g.Origin+g.Jacobian*xi,d,size(xi,2),1),0);
    F=reshape(F,space.Element.ValueShape,size(xi,2),[]);
    for component=1:space.Element.ValueShape
        A=reshape(F(component,:,:),size(xi,2),[]);
        gram=gram+abs(g.Determinant)*(A'*(w(:).*A));
    end
end
end

function [X,w]=entitySamples(entity,n)
k=entity.Dimension;
if k==0,X=entity.Vertices;w=1;return;end
[eta,w]=independentRule(k,n,size(entity.Vertices,2)>k+1||k==1);
v=entity.Vertices;
if k==1
    X=mean(v,2)+(v(:,2)-v(:,1))*eta;
elseif size(v,2)==3
    X=v(:,1)+(v(:,2:3)-v(:,1))*eta;
else
    A=[v(:,2)-v(:,1),v(:,4)-v(:,1)];X=mean(v,2)+A*eta;
end
end

function [X,w]=independentRule(d,n,tensor)
j=1:n-1;b=j./sqrt(4*j.^2-1);[Q,D]=eig(diag(b,1)+diag(b,-1));[z,order]=sort(diag(D));z=reshape(z,1,[]);weights=2*Q(1,order).^2;
if tensor,z=z/2;weights=weights/2;else,z=(z+1)/2;weights=weights/2;end
ids=cell(1,d);[ids{:}]=ndgrid(1:n);N=numel(ids{1});X=zeros(d,N);w=ones(1,N);
for a=1:d,ii=ids{a}(:).';X(a,:)=z(ii);w=w.*weights(ii);end
if ~tensor
    cube=X;
    for a=1:d
        for earlier=1:a-1,X(a,:)=X(a,:).*(1-cube(earlier,:));end
        w=w.*(1-cube(a,:)).^(d-a);
    end
end
end

function element=makeElement(family,type,p,variant)
switch family
    case "Lagrange",element=mdemat.common.fem.lagrangeElement(type,p);
    case "Discontinuous"
        if variant=="nodal",element=mdemat.common.fem.lagrangeElement(type,p,conformity="L2");else,element=mdemat.common.fem.modalElement(type,p);end
    case "CrouzeixRaviart",element=mdemat.common.fem.crouzeixRaviartElement(type);
    case "Hermite",element=mdemat.common.fem.hermiteElement(type);
    case "BognerFoxSchmit",element=mdemat.common.fem.bognerFoxSchmitElement(type);
    case "Morley",element=mdemat.common.fem.morleyElement(type);
    case "Bell",element=mdemat.common.fem.bellElement(type);
    case "Argyris",element=mdemat.common.fem.argyrisElement(type);
    case "RT",element=mdemat.common.fem.raviartThomasElement(type,p);
    case "BDM",element=mdemat.common.fem.brezziDouglasMariniElement(type,p);
    case "N1E",element=mdemat.common.fem.nedelecFirstElement(type,p);
    case "N2E",element=mdemat.common.fem.nedelecSecondElement(type,p);
    otherwise,error('mdemat:verify:FemFamily','Unknown required family %s.',family);
end
end

function mesh=makeMesh(type)
switch type
    case "interval",mesh=mdemat.data.mesh.Grid({[-.7,.2,1.4]});
    case "triangle",mesh=mdemat.data.mesh.Triangulation([0,0;1.3,.1;.2,.9;1.4,1.2],[1,2,3;2,4,3]);
    case "tetrahedron",mesh=mdemat.data.mesh.Triangulation([0,0,0;1.3,.1,0;.2,.9,0;.1,.2,1.1;.3,.1,-.8],[1,2,3,4;3,2,1,5]);
    case "quadrilateral",mesh=mdemat.data.mesh.Grid({[-.4,.3,1.2],[-.2,1.1]});
    case "hexahedron",mesh=mdemat.data.mesh.Grid({[-.4,.3,1.2],[-.2,1.1],[-.3,.8]});
    otherwise,error('mdemat:verify:FemCell','Unknown required cell %s.',type);
end
end

function n=expectedDimension(family,type,p)
d=cellDimension(type);tensor=any(type==["quadrilateral","hexahedron"]);
switch family
    case {"Lagrange","Discontinuous"}
        if tensor,n=(p+1)^d;else,n=nchoosek(p+d,d);end
    case "CrouzeixRaviart",n=d+1;
    case "Hermite",n=4;
    case "BognerFoxSchmit",n=16;
    case "Morley",n=6;
    case "Bell",n=18;
    case "Argyris",n=21;
    case "RT"
        if tensor,n=d*(p+2)*(p+1)^(d-1);else,n=d*nchoosek(p+d,d)+nchoosek(p+d-1,d-1);end
    case "N1E"
        if tensor,n=d*(p+1)*(p+2)^(d-1);
        elseif d==2,n=(p+1)*(p+3);else,n=(p+1)*(p+3)*(p+4)/2;end
    case {"BDM","N2E"},n=d*nchoosek(p+d,d);
end
end

function [E,C]=physicalFields(family,type,p)
d=cellDimension(type);tensor=any(type==["quadrilateral","hexahedron"]);
if ~any(family==["RT","BDM","N1E","N2E"])
    if family=="Bell",p=4;elseif family=="CrouzeixRaviart",p=1;end
    E=enumerate(d,p,tensor);C=reshape(eye(size(E,1)),size(E,1),1,[]);return
end
if any(family==["BDM","N2E"]),E=enumerate(d,p,false);C=componentMonomials(E,d,[]);return;end
E=enumerate(d,p+1,tensor);
if tensor
    C=zeros(size(E,1),d,0);
    for component=1:d
        if family=="RT",bounds=p*ones(1,d);bounds(component)=p+1;
        else,bounds=(p+1)*ones(1,d);bounds(component)=p;end
        active=find(all(E<=bounds,2));
        for row=active.',q=zeros(size(E,1),d);q(row,component)=1;C(:,:,end+1)=q;end %#ok<AGROW>
    end
    return
end
C=componentMonomials(E,d,find(sum(E,2)<=p));H=enumerate(d,p,false);H=H(sum(H,2)==p,:);
for h=1:size(H,1)
    if family=="RT"
        q=zeros(size(E,1),d);
        for component=1:d,a=H(h,:);a(component)=a(component)+1;q(all(E==a,2),component)=1;end
        C(:,:,end+1)=q; %#ok<AGROW>
    elseif d==2
        q=zeros(size(E,1),d);a=H(h,:);a(2)=a(2)+1;q(all(E==a,2),1)=-1;
        a=H(h,:);a(1)=a(1)+1;q(all(E==a,2),2)=1;C(:,:,end+1)=q; %#ok<AGROW>
    else
        % The overcomplete cross-product generators are an independent
        % oracle for the tangency kernel used by the implementation.
        for axis=1:3
            q=zeros(size(E,1),d);other=setdiff(1:3,axis);
            a=H(h,:);a(other(2))=a(other(2))+1;q(all(E==a,2),other(1))=1;
            a=H(h,:);a(other(1))=a(other(1))+1;q(all(E==a,2),other(2))=-1;
            C(:,:,end+1)=q; %#ok<AGROW>
        end
    end
end
end

function C=componentMonomials(E,d,active)
if isempty(active),active=1:size(E,1);end
C=zeros(size(E,1),d,d*numel(active));j=0;
for component=1:d
    for row=reshape(active,1,[]),j=j+1;C(row,component,j)=1;end
end
end

function E=enumerate(d,p,tensor)
axes=cell(1,d);[axes{:}]=ndgrid(0:p);E=zeros(numel(axes{1}),d);
for j=1:d,E(:,j)=axes{j}(:);end
if ~tensor,E=E(sum(E,2)<=p,:);end
end

function F=polynomials(E,C,X,order)
d=size(X,1);nq=size(X,2);ne=size(X,3);nf=size(C,3);nv=size(C,2);points=reshape(X,d,[]);N=size(points,2);
if order==0
    derivatives=zeros(1,d);
elseif order==1
    derivatives=eye(d);
else
    derivatives=zeros(d*d,d);
    for a=1:d
        for b=1:d
            derivatives(a+d*(b-1),a)=derivatives(a+d*(b-1),a)+1;
            derivatives(a+d*(b-1),b)=derivatives(a+d*(b-1),b)+1;
        end
    end
end
out=zeros(nv,size(derivatives,1),N,nf);
for derivative=1:size(derivatives,1)
    alpha=E-derivatives(derivative,:);valid=all(alpha>=0,2);rows=find(valid);
    monomials=ones(numel(rows),N);factor=ones(numel(rows),1);
    for a=1:d
        monomials=monomials.*points(a,:).^alpha(rows,a);
        for j=0:derivatives(derivative,a)-1,factor=factor.*(E(rows,a)-j);end
    end
    for component=1:nv
        coeff=reshape(C(rows,component,:),numel(rows),nf);
        out(component,derivative,:,:)=reshape((coeff.'*(factor.*monomials)).',1,1,N,nf);
    end
end
if order==0
    F=reshape(out,nv,nq,ne,nf);
elseif order==1
    F=reshape(out,nv,d,nq,ne,nf);
else
    F=reshape(out,nv,d,d,nq,ne,nf);
end
end

function d=cellDimension(type)
if type=="interval",d=1;elseif any(type==["triangle","quadrilateral"]),d=2;else,d=3;end
end
function xi=points(d,tensor)
if tensor,xi=[-.31,.07,.28;.22,-.13,.33;-.17,.24,-.29];else,xi=[.11,.21,.37;.19,.13,.22;.17,.09,.12];end
xi=xi(1:d,:);
end
function errorValue=relative(a,b)
require(numel(a)==numel(b),'Output field axes lost or gained entries.');
errorValue=norm(a(:)-b(:))/max(1,norm(b(:)));
end
function require(condition,message)
if ~condition,error('mdemat:verify:FemCase','%s',message);end
end
