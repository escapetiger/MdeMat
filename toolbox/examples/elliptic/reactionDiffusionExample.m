function result=reactionDiffusionExample(options)
%REACTIONDIFFUSIONEXAMPLE Manufactured cubic steady reaction-diffusion.
%   Mesh selection changes the actual difference stencil, never the PDE.
%   Result.Tables.Accuracy measures the physical nodal maximum error.
arguments
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.plot (1,1) logical
    options.outputDirectory (1,1) string
    options.overwrite (1,1) logical
    options.resolution (1,1) double {mustBeInteger,mustBeFinite,mustBePositive}
    options.configFile (1,1) string
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath));
addpath(fileparts(fileparts(mfilename('fullpath'))));
[mesh,operator,points]=mdematstudy.fdmExampleMesh([0,1],options.resolution, ...
    meshType=options.meshType,meshSeed=options.meshSeed);
x=points(1,:).';exact=1+x.*(1-x);
referenceSource=mdematstudy.referenceSource(@(X)1+X(1,:).*(1-X(1,:)));
face=@(side)struct('Axis',1,'Side',side,'Alpha',1,'Beta',0,'Values',1);
owner=mdemat.application.elliptic.FiniteDifferenceReactionDiffusionSolver(mesh,operator=operator);
[solution,report]=owner.solve(2+exact.^3,@(u)u.^3,@(u)3*u.^2, ...
    [face("lower"),face("upper")],initial=ones(size(x)));
result=mdematstudy.finishFdmExample("reactionDiffusion",owner,solution,report,exact,points,options);
result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
result.Details.Options=optionInfo;
end
