function report=pdeAlgorithmsStudy(options)
%PDEALGORITHMSSTUDY Reproducible cold/prepared custom PDE component costs.
%   Reports raw samples and a conservative numeric-array model separately
%   from timings. Ratios compare the same new algorithm with/without cached
%   preparation; they are not a before/after claim about older PDE solvers.
%   Run in a fresh MATLAB process, without concurrent timing workloads.
arguments
    options.cells (1,:) double {mustBePositive,mustBeInteger,mustBeFinite} = [32,128]
    options.repeats (1,1) double {mustBePositive,mustBeInteger,mustBeFinite} = 5
    options.outputFile (1,1) string = ""
end
rows=struct([]);
for count=options.cells
    mesh=mdemat.data.mesh.Grid.uniform([0,1],count);
    space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",2,conformity="L2"));
    state=space.fit(@(X).4+.05*sin(2*pi*X(1,:)));
    law=mdemat.application.hyperbolic.conservationLawProblem(@(~,~,u)reshape(u.^2/2,1,1,[]), ...
        @(~,~,l,r,~)max(abs(l),abs(r)),0);
    flux=mdemat.custom.dg.ConservationLawAssembly(space);flux.prepare();
    rows=[rows,measure("conservation residual",count,@()coldConservation(space,state,law), ...
        @()flux.residual(state,0,law),options.repeats,flux.PreparedBytes)]; %#ok<AGROW>
    assembly=mdemat.custom.dg.LdgEllipticAssembly(space,coefficient=@(X)1+.2*cos(2*pi*X(1,:)), ...
        reaction=1,boundaryType="periodic");
    matrix=assembly.assembleSystem();description=whos('matrix'); %#ok<NASGU> whos measures sparse storage
    rows=[rows,measure("weighted LDG assembly",count,@()coldElliptic(space), ...
        @()assembly.assembleSystem(),options.repeats,description.bytes)]; %#ok<AGROW>
    potential=struct('Potential',@(u)u.^3,'Derivative',@(u)3*u.^2,'Secant',@(a,b)a.^2+a.*b+b.^2, ...
        'DiffusivityBound',2,'Source',0,'BoundaryType',"periodic");
    doc=mdemat.custom.dg.DoublyConservativeLdgAssembly(space);doc.prepare();
    rows=[rows,measure("DoC potential residual",count,@()coldPotential(space,state,potential), ...
        @()doc.residual(state,0,potential),options.repeats,NaN)]; %#ok<AGROW>
end
report=struct('Version','1.0.0','MATLAB',version,'Computer',computer,'Series',rows, ...
    'Scope','Same algorithm cold versus prepared; numeric bytes exclude MATLAB object/allocator overhead and process peak.', ...
    'TimingPolicy','Serial calls; one warm-up; raw repeated wall-clock samples; no speed threshold.');
if strlength(options.outputFile)>0
    parent=fileparts(options.outputFile);if strlength(parent)>0&&~isfolder(parent),mkdir(parent);end
    fid=fopen(options.outputFile,'w');assert(fid>=0,'mdemat:benchmark:Output','Cannot write PDE benchmark.');
    guard=onCleanup(@()fclose(fid));fprintf(fid,'%s\n',jsonencode(report,PrettyPrint=true)); %#ok<NASGU>
end
end
function row=measure(name,count,cold,prepared,repeats,bytes)
a=cold();b=prepared();difference=norm(a-b,'fro')/max(1,norm(a,'fro'));
assert(difference<2e-12,'mdemat:benchmark:PdeCache','Prepared and cold mathematics differ.');
tc=zeros(1,repeats);tp=tc;
for j=1:repeats
    if mod(j,2)==1
        clock=tic;a=cold();tc(j)=toc(clock);clock=tic;b=prepared();tp(j)=toc(clock);
    else
        clock=tic;b=prepared();tp(j)=toc(clock);clock=tic;a=cold();tc(j)=toc(clock);
    end
    assert(norm(a-b,'fro')<=2e-12*max(1,norm(a,'fro')),'mdemat:benchmark:PdeCache','Repeat changed the discrete operation.');
end
row=struct('Algorithm',name,'Cells',count,'ColdSeconds',tc,'PreparedSeconds',tp, ...
    'ColdMedian',median(tc),'PreparedMedian',median(tp),'PreparationReuseRatio',median(tc)/median(tp), ...
    'RelativeDifference',difference,'DeclaredNumericBytes',bytes);
end
function value=coldConservation(space,state,law)
a=mdemat.custom.dg.ConservationLawAssembly(space);value=a.residual(state,0,law);
end
function value=coldElliptic(space)
a=mdemat.custom.dg.LdgEllipticAssembly(space,coefficient=@(X)1+.2*cos(2*pi*X(1,:)),reaction=1,boundaryType="periodic");
value=a.assembleSystem();
end
function value=coldPotential(space,state,law)
a=mdemat.custom.dg.DoublyConservativeLdgAssembly(space);value=a.residual(state,0,law);
end
