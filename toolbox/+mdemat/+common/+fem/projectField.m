function [G,report] = projectField(space, func, options)
    %PROJECTFIELD Physical L2 projection; solve the consistent mass equation.
    %
    %   G = projectField(space, func) assembles the finite element
    %   vector from a source function @a func using volume
    %   integration.
    %
    %   G = projectField(space, func, args=args) passes additional
    %   arguments @a args to the function evaluation.
    %   quadratureDegree selects source integration for physical-dual recipe
    %   elements. Explicit reference expansions retain their owned rule and
    %   coefficient stages; rebuilding their rule is an element operation.

    arguments
        space mdemat.common.fem.Space
        func{mustBeA(func, {'numeric', 'function_handle'})}
        options.args = {}
        options.constraints (1,1) struct = struct()
        options.tolerance (1,1) double {mustBeFinite,mustBePositive} = 1e-10
        options.quadratureDegree = []
    end

    if ~isempty(space.Element.Recipe)
        source=func;
        if isa(func,'function_handle')&&~isempty(options.args)
            source=@(X)func(X,options.args{:});
        end
        rhs=mdemat.common.fem.assembleLoad(space,source,quadratureDegree=options.quadratureDegree);
        if isempty(fieldnames(options.constraints))
            [G,report]=mdemat.common.fem.solveMass(space,rhs,tolerance=options.tolerance);
        else
            mass=mdemat.common.fem.assembleMass(space);
            [reduced,load]=mdemat.common.fem.reduceSystem(mass,rhs,options.constraints);
            solver=mdemat.common.linalg.DirectSolver(method="direct",preconditioner="none",tol=options.tolerance);
            [z,report]=solver.solve(A=reduced,b=load);
            G=mdemat.common.fem.expandSolution(z,options.constraints);
        end
        return
    end
    if ~isempty(options.quadratureDegree)
        error('mdemat:fem:ProjectionQuadrature','Explicit reference expansions use their owned quadrature; bind a new element rule to change it.');
    end
    assert(isempty(fieldnames(options.constraints)),'mdemat:fem:ProjectionConstraints', ...
        'Explicit reference expansions have independent cell coefficients.');

    nl = space.NLocalDofs;
    volume = space.Element.volumeData();
    nq = volume.NPoints;
    xRef = volume.Nodes;
    U = space.feval(func, xRef, args = options.args);
    U = reshape(U, nq, []);
    % Test functions are conjugated in the Hermitian L2 product.
    L = space.Element.sampleMoments(U);
    L = space.Element.solveMoments(L);
    L = reshape(L, nl, []);
    G = mdemat.common.fem.scatterVector(space,mdemat.common.fem.localLoadBlock(space,L));
    if nargout>1
        report=struct('converged',true,'normalization','referenceLocal', ...
            'scope','Exact reference Gram solve on each independent affine cell.');
    end
end
