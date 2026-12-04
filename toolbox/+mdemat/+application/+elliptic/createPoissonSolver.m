function solver=createPoissonSolver(space,options)
%CREATEPOISSONSOLVER Select one actual DG method at construction only.
arguments
    space (1,1) mdemat.common.fem.Space
    options.method (1,1) string {mustBeMember(options.method,["ldg","pdg"])} = "ldg"
    options.penaltyType (2,2) cell = {'boundary','right';'left',''}
    options.residualTolerance (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1e-10
    options.compatibilityTolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 1e-10
    options.linearSolver = []
end
name=options.method;options=rmfield(options,'method');parameters=namedargs2cell(options);
if name=="ldg",solver=mdemat.application.elliptic.LdgPoissonSolver(space,parameters{:});
else,solver=mdemat.application.elliptic.PdgPoissonSolver(space,parameters{:});end
end
