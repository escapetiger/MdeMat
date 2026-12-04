classdef NonconformingEllipticSolver < mdemat.application.elliptic.PrimalPoissonSolver
    %NONCONFORMINGELLIPTICSOLVER General scalar -div(K grad u)+b.grad u+c*u.
    %   Fixed real K has positive symmetric part at integration samples.
    %   Reaction/Robin coefficients are nonnegative. Mixed boundary data and
    %   explicit periodic affine constraints are supplied to solve.
    methods
        function obj=NonconformingEllipticSolver(space,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                options.coefficient = 1
                options.reaction = 0
                options.drift = 0
                options.robinCoefficient = 1
                options.quadratureDegree = []
                options.tolerance (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1e-10
                options.linearSolver = []
            end
            if space.Element.ValueShape~=1
                error('mdemat:elliptic:ScalarSpace','The general elliptic solver requires a scalar finite-element space; independent fields use coefficient columns.');
            end
            K=mdemat.application.internal.positiveCoefficient(options.coefficient,space.NDims,"diffusion");
            c=mdemat.application.internal.positiveCoefficient(options.reaction,space.NDims,"reaction");
            alpha=mdemat.application.internal.positiveCoefficient(options.robinCoefficient,space.NDims,"Robin");
            obj@mdemat.application.elliptic.PrimalPoissonSolver(space,"nonconformingH1",coefficient=K, ...
                reaction=c,drift=options.drift,robinCoefficient=alpha,quadratureDegree=options.quadratureDegree, ...
                tolerance=options.tolerance,linearSolver=options.linearSolver);
        end
    end
end
