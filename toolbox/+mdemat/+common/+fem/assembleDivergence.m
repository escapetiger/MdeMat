function A = assembleDivergence(test, trial, options)
%ASSEMBLEDIVERGENCE Physical-dual divergence form with conjugated test functions.
% Coefficients are constants, Layout="cell" records with unique ElementIds,
% or callbacks on d-by-nq-by-ne points. Tensor axes precede nq/ne axes.
% elements=[] is empty; repeated/reordered cell IDs are retained.
% maxBytes bounds local and COO workspaces; the output is native sparse.

arguments
    test
    trial = test
    options.coefficient = 1
    options.reaction = 0
    options.elements (1,:) double = 1:test.NMeshElements
    options.quadratureDegree = []
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end
form=mdemat.common.fem.DivergenceForm(test,trial,coefficient=options.coefficient,reaction=options.reaction, ...
    elements=options.elements,quadratureDegree=options.quadratureDegree,maxBytes=options.maxBytes);
A=form.assemble();
end
