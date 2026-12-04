function data = modalExpansionData(nDims, order, options)
    % MODAL Create modal reference expansion with orthogonal basis.
    %
    %   obj = modal(nDims, order) creates a reference expansion using
    %   CompiledOrthogonalBasis with 'monic_unit_legendre' and 'Q' pattern.
    %
    %   obj = modal(nDims, order, options) allows customization:
    %   - options.pattern: Basis pattern ('Q' default, 'P' supported)

    arguments
        nDims (1,1) double {mustBeFinite,mustBePositive,mustBeInteger}
        order (1,1) double {mustBeFinite,mustBePositive,mustBeInteger}
        options.pattern {mustBeMember(options.pattern, {'P', 'Q'})} = 'Q'
    end

    %< Create unit orthotope geometry
    bbox = repmat([-1/2, 1/2], 1, nDims);
    geometry = mdemat.data.geometry.Orthotope(bbox);

    %< Create orthogonal basis functions
    U = mdemat.data.function.CompiledOrthogonalBasis(order, 'monic_unit_legendre');
    U = repmat(U, 1, nDims);

    %< Create separable basis with specified pattern
    basis = mdemat.data.function.SeparableFunction(Factors=U, Pattern=options.pattern);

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
        'Representation','modal','Mass',mass,'Design',mass);
end

