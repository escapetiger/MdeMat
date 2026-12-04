function data = nodalExpansionData(nDims, order)
    % NODAL Create nodal reference expansion with interpolation basis.
    %
    %   obj = nodal(nDims, order) creates a reference expansion using
    %   CompiledInterpolationBasis with 'unit_gauss_legendre_lagrange'
    %   and 'Q' pattern.

    arguments
        nDims (1,1) double {mustBeFinite,mustBePositive,mustBeInteger}
        order (1,1) double {mustBeFinite,mustBePositive,mustBeInteger}
    end

    %< Create unit orthotope geometry
    bbox = repmat([-1/2, 1/2], 1, nDims);
    geometry = mdemat.data.geometry.Orthotope(bbox);

    %< Create interpolation basis functions
    U = mdemat.data.function.CompiledInterpolationBasis(order, 'unit_gauss_legendre_lagrange');
    U = repmat(U, 1, nDims);

    %< Create separable basis with Q pattern
    basis = mdemat.data.function.SeparableFunction(Factors=U, Pattern='Q');

    %< Create volume integrator
    volumeRule = mdemat.common.integrate.GaussLegendreRule(nDims);
    volumeIntegrator = mdemat.common.integrate.Integrator(volumeRule);
    volumeIntegrator.setPoints(geometry, basis.NFactorCodims);

    %< Create face integrators for all boundaries
    fluxIntegrators = arrayfun(@(i) mdemat.common.integrate.Integrator(volumeRule), 1:2*nDims);
    for i = 1:(2 * nDims)
        a = bbox(1:2:end);
        b = bbox(2:2:end);
        d = ceil(i/2);
        if mod(i, 2) == 0
            a(d) = b(d);
        else
            b(d) = a(d);
        end
        bboxF = [a(:).'; b(:).'];
        faceGeometry = mdemat.data.geometry.Orthotope(bboxF(:));
        fluxIntegrators(i).setBoundaryPoints(faceGeometry, basis.NFactorCodims);
    end

    samples=basis.eval(volumeIntegrator.Nodes);
    mass=mdemat.common.integrate.weightedGram(samples,volumeIntegrator.Weights);
    data=struct('Geometry',geometry,'Basis',basis,'Volume',volumeIntegrator,'Flux',fluxIntegrators, ...
        'Representation','nodal','Mass',mass,'Design',samples.');
end
