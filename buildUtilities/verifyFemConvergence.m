function report=verifyFemConvergence(options)
%VERIFYFEMCONVERGENCE Save actual PDE errors/orders and scaled mixed inf-sup.
%   R=verifyFemConvergence(outputFile="...json",failOnFailure=false) collects
%   every attempted level before reporting failures. JSON contains raw rows,
%   qualified targets, residuals, physical h/DoFs and all observed orders.
%   Call without outputFile for a nonwriting study. Use caseIds to diagnose
%   selected named cases; omission executes the complete representative set.
%   levels3D=[] selects CG [4,6,8] and RT/N1 [2,3,4]; a nonempty explicit
%   vector overrides both. Resolved per-case resolutions are saved.
%   The returned Tables retain exact mathematical rows; development-only
%   verification fixtures do not enter the public application examples.
arguments
    options.outputFile (1,1) string = ""
    options.failOnFailure (1,1) logical = true
    options.verbose (1,1) logical = false
    options.caseIds (1,:) string = strings(1,0)
    options.levels (1,:) double = [2,4,8]
    options.levels3D (1,:) double = []
    options.maxExtraRefinements (1,1) double = 2
    options.maxGlobalDofs (1,1) double = 12000
    options.maxInfSupDofs (1,1) double = 2500
    options.solverTolerance (1,1) double = 1e-11
end
report=mdemat.application.femConvergence(caseIds=options.caseIds,levels=options.levels,levels3D=options.levels3D, ...
    maxExtraRefinements=options.maxExtraRefinements,maxGlobalDofs=options.maxGlobalDofs, ...
    maxInfSupDofs=options.maxInfSupDofs,solverTolerance=options.solverTolerance,verbose=options.verbose,failOnFailure=false);
if strlength(options.outputFile)>0
    numeric=rmfield(report,'Tables');file=fopen(options.outputFile,'w');
    if file<0,error('mdemat:verify:FemOutput','Cannot write FEM convergence output.');end
    cleanup=onCleanup(@()fclose(file));fprintf(file,'%s\n',jsonencode(numeric,PrettyPrint=true));clear cleanup
end
if ~report.Passed&&options.failOnFailure
    failed=find([report.Summary.Status]=="failed",1);
    error('mdemat:verify:FemConvergence','%d refinement cases failed. First %s: %s', ...
        report.FailedCases,report.Summary(failed).CaseId,report.Summary(failed).Reason);
end
end
