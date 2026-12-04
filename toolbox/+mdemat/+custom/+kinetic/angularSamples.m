function space = angularSamples(nDims, order, options)
    % NODAL Create angular representation with RBF basis.
    %
    %   obj = nodal(nDims, order) creates an angular representation using
    %   radial basis functions (RBF).
    %
    %   obj = nodal(nDims, order, options) allows customization:
    %   - options.reduction: Reduction type ('topology' or 'symmetry', default: 'topology')
    %   - options.radius: Sphere radius (default: 1)
    %   - options.kernel: RBF kernel type ('gaussian', default: 'gaussian')
    %   - options.epsilon: RBF shape parameter (default: 1)

    arguments
        nDims (1,1) double {mustBeFinite,mustBeInteger,mustBeMember(nDims,[1,2,3])}
        order (1,:) double {mustBeFinite,mustBePositive,mustBeInteger}
        options.reduction{mustBeMember(options.reduction, {'', 'topology', 'symmetry'})} = 'topology'
        options.radius (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1
        options.kernel{mustBeText} = 'gaussian'
        options.epsilon{mustBeNumeric} = []
    end

    radius = options.radius;
    reduction = options.reduction;

    %< Determine number of integration points
    np = order;
    epsilon = options.epsilon;

    %< Create geometry, integrator, and basis based on dimensions and reduction
    if nDims == 1 && strcmp(reduction, 'topology')
        % A = 1 / 2;
        geometry = mdemat.data.geometry.Sphere(0, radius);
        R = mdemat.common.integrate.GaussTrapezoidalRule(1, coord = 'car');
        % E = mdemat.data.function.Constant(1, A);
        integrator = mdemat.common.integrate.Integrator(R);
        integrator.setPoints(geometry, min(2, np));
        % integrator.addWeightFunction(@(v) 1./E.eval(v));

    elseif nDims == 1 && strcmp(reduction, 'symmetry')
        % A = 1 / (2 * radius);
        geometry = mdemat.data.geometry.Orthotope([-radius, radius]);
        R = mdemat.common.integrate.GaussLegendreRule(1);
        % E = mdemat.data.function.Constant(1, A);
        integrator = mdemat.common.integrate.Integrator(R);
        integrator.setPoints(geometry, np);
        % integrator.addWeightFunction(@(v) 1./E.eval(v));

    elseif nDims == 2 && strcmp(reduction, 'topology')
        % A = 1 / (2 * pi * radius);
        geometry = mdemat.data.geometry.Sphere([0, 0], radius);
        R = mdemat.common.integrate.GaussTrapezoidalRule(2, coord = 'cossph');
        % E = mdemat.data.function.Constant(1, A);
        integrator = mdemat.common.integrate.Integrator(R);
        integrator.setPoints(geometry, np);
        % integrator.addWeightFunction(@(v) 1./E.eval(v));

    else %< nDims >= 3
        % A = 1 / (4 * pi * radius^2);
        geometry = mdemat.data.geometry.Sphere([0, 0, 0], radius);
        R = mdemat.common.integrate.GaussTrapezoidalRule(3, coord = 'cossph');
        % E = mdemat.data.function.Constant(1, A);
        integrator = mdemat.common.integrate.Integrator(R);
        integrator.setPoints(geometry, np);
        % integrator.addWeightFunction(@(v) 1./E.eval(v));
    end

    %< Create RBF basis function
    if isempty(epsilon)
        nodes = integrator.Nodes;
        count = size(nodes, 2);
        differences = reshape(nodes, size(nodes, 1), count, 1) - ...
            reshape(nodes, size(nodes, 1), 1, count);
        distances = reshape(vecnorm(differences, 2, 1), count, count);
        distances(1:count+1:end) = Inf;
        h = min(distances, [], 'all');
        if count == 1
            h = 1;
        end
        assert(isfinite(h) && h > 0, 'MdeMat:SphereElement:DuplicateNodes', ...
            'Velocity interpolation nodes must be distinct.');
        % The default is a native-node discrete-ordinates extension,
        % not a certified continuous angular reconstruction. Explicit
        % kernel/epsilon retain the declared Euclidean chart RBF.
        epsilon = 1e5 / h;
    else
        epsilon = options.epsilon;
    end
    B = mdemat.data.function.RbfKernelBasis(integrator.Nodes, ...
        kernel = options.kernel, epsilon = epsilon);

    space=mdemat.custom.kinetic.AngularSampleSpace(B,geometry,integrator,reduction);
end
