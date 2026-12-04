function space = angularSpace(nDims, order, options)
    % MODAL Create angular representation with orthogonal basis.
    %
    %   obj = modal(nDims, order) creates an angular representation using
    %   orthogonal basis functions (Legendre, Fourier, or Spherical
    %   Harmonics).
    %
    %   obj = modal(nDims, order, options) allows customization:
    %   - options.reduction: Reduction type ('topology' or 'symmetry', default: 'topology')
    %   - options.radius: Sphere radius (default: 1)

    arguments
        nDims (1,1) double {mustBeFinite,mustBeInteger,mustBeMember(nDims,[1,2,3])}
        order (1,1) double {mustBeFinite,mustBePositive,mustBeInteger}
        options.reduction{mustBeMember(options.reduction, {'', 'topology', 'symmetry'})} = 'topology'
        options.radius (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1
        options.np{mustBeNumeric} = []
    end

    radius = options.radius;
    reduction = options.reduction;

    assert(nDims~=1 || ~strcmp(reduction,'topology') || order<=2, ...
        'mdemat:fem:ZeroSphereModeCount', ...
        'S^0 supports at most two independent modes; use symmetry reduction for interval modes.');

    %< Determine number of integration points
    if isempty(options.np)
        np = 0;
    else
        np = options.np;
    end
    if nDims == 1 && strcmp(reduction, 'topology')
        np = max(np, 2);
    elseif nDims == 1 && strcmp(reduction, 'symmetry')
        np = max(np, order+1);
    elseif nDims == 2 && strcmp(reduction, 'topology')
        np = max(np, 2*(order-1)+2);
    else
        np = max(np, [order+1, 2*(order-1)+2]);
    end

    %< Create geometry, integrator, and basis based on dimensions
    %< and reduction
    if nDims == 1 && strcmp(reduction, 'topology')
        A = 1 / 2;
        geometry = mdemat.data.geometry.Sphere(0, radius);
        R = mdemat.common.integrate.GaussTrapezoidalRule(1, coord = 'car');
        sqrtE = mdemat.data.function.Constant(1, sqrt(A));
        integrator = mdemat.common.integrate.Integrator(R);
        integrator.setPoints(geometry, min(2, np));
        integrator.Weights = integrator.Weights/A;

        maxDegree = order - 1;
        F = mdemat.data.function.LegendreBasis(maxDegree, isNormalized = true);

    elseif nDims == 1 && strcmp(reduction, 'symmetry')
        A = 1 / (2 * radius);
        geometry = mdemat.data.geometry.Orthotope([-radius, radius]);
        R = mdemat.common.integrate.GaussLegendreRule(1);
        sqrtE = mdemat.data.function.Constant(1, sqrt(A));
        integrator = mdemat.common.integrate.Integrator(R);
        integrator.setPoints(geometry, np);
        integrator.Weights = integrator.Weights/A;

        maxDegree = order - 1;
        F = mdemat.data.function.LegendreBasis(maxDegree, isNormalized = true);

    elseif nDims == 2 && strcmp(reduction, 'topology')
        A = 1 / (2 * pi * radius);
        geometry = mdemat.data.geometry.Sphere([0, 0], radius);
        R = mdemat.common.integrate.GaussTrapezoidalRule(2, coord = 'cossph');
        sqrtE = mdemat.data.function.Constant(1, sqrt(A));
        integrator = mdemat.common.integrate.Integrator(R);
        integrator.setPoints(geometry, np);
        integrator.Weights = integrator.Weights/A;

        maxDegree = order - 1;
        F = mdemat.data.function.FourierBasis(maxDegree, isNormalized = true);

    else %< nDims >= 3
        A = 1 / (4 * pi * radius^2);
        geometry = mdemat.data.geometry.Sphere([0, 0, 0], radius);
        R = mdemat.common.integrate.GaussTrapezoidalRule(3, coord = 'cossph');
        sqrtE = mdemat.data.function.Constant(2, sqrt(A));
        integrator = mdemat.common.integrate.Integrator(R);
        integrator.setPoints(geometry, np);
        integrator.Weights = integrator.Weights/A;

        maxDegree = order - 1;
        F = mdemat.data.function.SphericalHarmonicBasis(maxDegree, isNormalized = true);
    end

    %< Create basis function
    B = mdemat.data.function.Product(F, sqrtE);

    space=mdemat.common.spm.SpectralSpace(B,geometry, ...
        struct('Kind','angular-equilibrium-inverse','PhysicalDimension',nDims), ...
        integrator,reduction=reduction);
end
