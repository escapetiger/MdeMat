function A = applyDivergence(test, trial, x, options)
%APPLYDIVERGENCE Physical-dual divergence form with conjugated test functions.
% X is trial-ng-by-nFields for forward and test-ng-by-nFields for adjoint.
% testConstraints/trialConstraints apply P_test'*A*P_trial; affine g0 is
% deliberately excluded from the linear action and belongs in reduceSystem.

arguments
    test
    trial
    x
    options.coefficient = 1
    options.reaction = 0
    options.elements (1,:) double = 1:test.NMeshElements
    options.quadratureDegree = []
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
    options.testConstraints = []
    options.trialConstraints = []
    options.action (1,1) string {mustBeMember(options.action,["forward","adjoint"])} = "forward"
end
form=mdemat.common.fem.DivergenceForm(test,trial,coefficient=options.coefficient,reaction=options.reaction, ...
    elements=options.elements,quadratureDegree=options.quadratureDegree,maxBytes=options.maxBytes);
A=form.apply(x,testConstraints=options.testConstraints,trialConstraints=options.trialConstraints,action=options.action);
end
