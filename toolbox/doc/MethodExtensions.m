function result=MethodExtensions()
%METHODEXTENSIONS Inherit one concrete method and replace its actual stage.
%   Open doc/+methodexamples/StageAdjustedRk4.m to locate the entire
%   specialization: constructor declares the changed order/parameters, and
%   protected stageState changes only stage two. The normal owner still
%   validates and commits accepted state, clock, history and diagnostics.
%   Use the same pattern with NewtonSolver.computeDirection/searchTrial,
%   KslIntegrator.advanceS, or Study.solveCase; their mathematical signatures
%   differ intentionally. Independent QR/stencil/weight functions stay simple.
%   Unknown numerical records require an explicitly supplied matching concrete
%   instance. A record's class name never becomes an arbitrary constructor.
root=fileparts(fileparts(mfilename('fullpath')));old=path;
guard=onCleanup(@()path(old));addpath(fullfile(root,'doc'));
problem=struct('Rhs',@(~,y)y);h=.1;epsilon=.5;
standard=mdemat.common.ode.Exrk4Integrator();
variant=methodexamples.StageAdjustedRk4(epsilon);
standard.initialize(problem,1,0);variant.initialize(problem,1,0);
a=standard.advance(h);b=variant.advance(h);
expected=epsilon*(h^3/3+h^4/6+h^5/12);
saved=variant.snapshot();restored=methodexamples.StageAdjustedRk4(epsilon);
restored.restore(problem,saved);restored.advance(2*h);
R4=1+h+h^2/2+h^3/6+h^4/24;
result=struct('Standard',a,'Variant',b,'Difference',b-a,'ExpectedDifference',expected, ...
    'AdjustedStages',variant.AdjustedStages,'RestoredStages',restored.AdjustedStages, ...
    'ContinuationError',abs(restored.State-(R4*b+expected)), ...
    'DeclaredOrder',2,'AlgorithmIdentity',variant.methodIdentity());
end
