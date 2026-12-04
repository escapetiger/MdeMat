classdef TestDataGeometryContracts < matlab.unittest.TestCase
    methods (Test)

        function domainsRemainLightweightAtExtremeScales(test)
            domain = mdemat.data.geometry.Orthotope([-Inf, Inf, 0, 0]);
            test.verifyEqual(domain.magnitude(), 0);
            test.verifyError(@() domain.Vertices, 'mdemat:data:geometry:Orthotope:UnboundedVertices');
            wide = mdemat.data.geometry.Orthotope(repmat([-1, 1], 1, 50));
            test.verifyEqual(wide.NDims, 50);
            test.verifyError(@() wide.Vertices, 'mdemat:data:geometry:Orthotope:ExpansionBudget');
            ball = mdemat.data.geometry.Ball([0, 0], 1e-12);
            test.verifyTrue(ball.isInside([0; 0]));
            test.verifyFalse(ball.isOnBoundary([1e-6; 0]));
            test.verifyTrue(ball.isOnBoundary([1e-12; 0]));
            test.verifyEqual(mdemat.data.geometry.Sphere(0, 1e-100).magnitude(), 2);
            test.verifyEqual(mdemat.data.geometry.Sphere(0, 0).magnitude(), 1);
            test.verifyEqual(mdemat.data.geometry.Ball([1, 2], 3).BBox, [-2; 4; -1; 5]);
        end

        function finiteExtremeVerticesSelectRepresentableEndpoints(test)
            domain = mdemat.data.geometry.Orthotope([-1e308, 1e308]);
            test.verifyEqual(domain.Vertices, [-1e308, 1e308]);
            test.verifyTrue(all(isfinite(domain.Vertices), 'all'));
            box = mdemat.data.geometry.Orthotope([-1e308, 1e308, 2, 3]);
            test.verifyEqual(box.Vertices, [-1e308, -1e308, 1e308, 1e308; 2, 3, 2, 3]);
            test.verifyEqual(box.Faces, {[1, 2], [3, 4], [1, 3], [2, 4]});
            singleBounds = [-realmax('single'), realmax('single')];
            interval = mdemat.data.geometry.Simplex(singleBounds);
            test.verifyTrue(isfinite(interval.magnitude()));
            grid = mdemat.data.mesh.Grid({singleBounds});
            test.verifyEqual(grid.computeElementJacobians(), 2*double(realmax('single')));
        end

        function pointCalculusRejectsIntegerCoordinatesAtItsBoundary(test)
            owners = {mdemat.data.geometry.Ball([.5, .5], 1), ...
                mdemat.data.geometry.Sphere([.5, .5], 1), ...
                mdemat.data.geometry.Orthotope([0, 1, 0, 1]), ...
                mdemat.data.geometry.Simplex([0, 1, 0; 0, 0, 1])};
            for k = 1:numel(owners)
                owner = owners{k};name = regexp(class(owner), '[^.]+$', 'match', 'once');
                identifier = ['mdemat:data:geometry:', name, ':InvalidInput'];
                test.verifyError(@() owner.isInside(uint8([0; 0])), identifier);
                test.verifyError(@() owner.isOnBoundary(int64([0; 0])), identifier);
                test.verifyEqual(owner.isInside(single([.2; .2])), owner.isInside([.2; .2]));
            end
            test.verifyError(@() mdemat.data.geometry.Orthotope(uint64([0, 1])), ...
                'mdemat:data:geometry:Orthotope:InvalidInput');
            test.verifyError(@() mdemat.data.geometry.Ball(int64([0, 1]), 1), ...
                'mdemat:data:geometry:Ball:InvalidInput');
            grid = mdemat.data.mesh.Grid.uniform([0, 1], 2);
            test.verifyError(@() grid.collocate(uint8(0)), 'mdemat:data:mesh:Grid:InvalidPoints');
            test.verifyError(@() grid.collocate({int64(0)}), 'mdemat:data:mesh:Grid:InvalidPoints');
            mesh = mdemat.data.mesh.Triangulation([0; 1], [1, 2]);
            test.verifyError(@() mesh.collocate(uint8(0)), 'mdemat:data:mesh:Triangulation:InvalidPoints');
        end

        function simplexBoundaryExcludesPlaneExtensions(test)
            simplex = mdemat.data.geometry.Simplex([0, 1, 0; 0, 0, 1]);
            test.verifyFalse(simplex.isOnBoundary([2; 0]));
            test.verifyFalse(simplex.isInside([2; 0]));
            samples = reshape([0.2, 0.1, 0.4, 0.5; 0.2, 0.1, 0.3, 0.5], 2, 2, 2);
            test.verifySize(simplex.isInside(samples), [1, 2, 2]);
            test.verifySize(simplex.isOnBoundary(samples), [1, 2, 2]);
            for geometry = {simplex, mdemat.data.geometry.Ball([0, 0], 2), mdemat.data.geometry.Sphere([0, 0], 2), mdemat.data.geometry.Orthotope([-1, 1, -1, 1])}
                test.verifySize(geometry{1}.isInside(zeros(2, 0)), [1, 0]);
            end
        end

        function convexPolytopeUsesCompleteSupportingFacets(test)
            polytope = mdemat.data.geometry.Polytope([0, 1, 1, 0; 0, 0, 1, 1], {[1, 2], [2, 3], [3, 4], [4, 1]});
            [inside, boundary, outside] = mdemat.common.geometry.classifyPolytope(polytope, [0.99, 0.5, 2; 0.99, 0, 0]);
            test.verifyEqual(inside, [true, false, false]);
            test.verifyEqual(boundary, [false, true, false]);
            test.verifyEqual(outside, [false, false, true]);
            incomplete = mdemat.data.geometry.Polytope(polytope.Vertices, {[1, 2], [2, 3], [3, 4]});
            test.verifyError(@() mdemat.common.geometry.classifyPolytope(incomplete, [0.5; 0.5]), ...
                             'mdemat:common:geometry:classifyPolytope:IncompleteFaces');
        end

        function simplexJacobianMatchesTheActualMapping(test)
            vertices = [1, 2; 3, 2.5; 2, 5];
            mesh = mdemat.data.mesh.Triangulation(vertices, [1, 2, 3]);
            expected = [2, 1; 0.5, 3];
            test.verifyEqual(mesh.computeElementJacobians(), expected);
            point = [0.21; 0.37];
            h = 1e-6;
            difference = zeros(2);
            for axis = 1:2
                direction = zeros(2, 1);
                direction(axis) = h;
                difference(:, axis) = (mesh.collocate(point + direction) - mesh.collocate(point - direction)) / (2 * h);
            end
            test.verifyEqual(difference, expected, 'AbsTol', 4e-10);
            referenceGradient = expected.' * [3; -2];
            test.verifyEqual(mesh.computeElementInverseJacobians().' * referenceGradient, [3; -2], 'AbsTol', 2e-15);
            unit = mdemat.data.mesh.Triangulation([0, 0; 1, 0; 0, 1], [1, 2, 3]);
            for face = 1:3
                test.verifyEqual(unit.computeFaceJacobianDeterminants(1, face), 1, 'AbsTol', 5e-15);
            end
        end

        function faceIdentitiesAndBatchNeighborsStayAligned(test)
            mesh = mdemat.data.mesh.Triangulation([0, 0; 2, 0; 0.5, 1; 2, 2], [1, 2, 3; 2, 4, 3]);
            [neighbor, face] = mesh.findNeighborElements([1; 2; 1], 1);
            test.verifyEqual(neighbor, [2; 0; 2]);
            test.verifyEqual(face, [2; 0; 2]);
            test.verifyEqual(mesh.findInternalElements([2; 1; 1], 1), [1; 1]);
            n1 = mesh.computeOutwardNormals(1, 1);
            n2 = mesh.computeOutwardNormals(2, 2);
            test.verifyEqual(n1, -n2, 'AbsTol', 3e-15);
            before = rng;
            direction = mdemat.custom.dg.chooseFluxDirection(mesh);
            after = rng;
            test.verifyEqual(before, after);
            test.verifyEqual(norm(direction), 1, 'AbsTol', 3e-15);
            test.verifyGreaterThan(abs(n1.' * direction), 1e-12);
            line = mdemat.data.mesh.Triangulation([0; 1; 3], [1, 2; 2, 3]);
            test.verifyEqual(line.computeMeasure(), 1);
            test.verifySize(line.collocate([0, 1]), [1, 4]);
        end

        function gridPreservesFiniteCoordinatesAndAffineTruth(test)
            vertices = [1.6e308, 1.7e308];
            mesh = mdemat.data.mesh.Grid({vertices});
            test.verifyTrue(all(isfinite(mesh.Centroids{1})));
            test.verifyEqual(mesh.graphify().Vertices{1}, vertices(:));
            mesh = mdemat.data.mesh.Grid.uniform([1e16, 1e16 + 8], 3);
            test.verifyEqual(mesh.computeElementJacobians(), repmat(8 / 3, 1, 1, 3));
            record = mdemat.custom.execution.State.describeRepresentation(mesh);
            test.verifyEqual(record.type, 'mesh.uniform');
            restored = mdemat.custom.execution.State.restoreRepresentation(record);
            test.verifyTrue(restored.IsUniform);
            test.verifyEqual(restored.computeElementJacobians(), mesh.computeElementJacobians());
            test.verifyError(@() mdemat.data.mesh.Grid.uniform([0, 1, 2], 2), 'mdemat:data:mesh:Grid:InvalidBounds');
            test.verifyError(@() mdemat.data.mesh.Grid.uniform(repmat([0, 1], 1, 4), ...
                1e7*ones(1, 4)), 'mdemat:data:mesh:Grid:Capacity');
        end

        function emptySelectionsStayEmptyAcrossOwners(test)
            grid = mdemat.data.mesh.Grid.uniform([0, 1], 3);
            test.verifySize(grid.collocate([0, 0.25], []), [1, 0]);
            test.verifySize(grid.computeElementJacobians([]), [1, 1, 0]);
            test.verifySize(grid.computeOutwardNormals([], 1), [1, 0]);
            space = mdemat.common.fem.Space(grid, mdemat.common.fem.orthotopeExpansion(1, 2));
            test.verifyEmpty(space.dofIndices([]));
            test.verifyEmpty(mdemat.common.fem.dofIndices(space,1,[]));
            test.verifySize(space.eval(0, ones(space.NGlobalDofs, 2), EI = [], coefficientLayout = 'global'), [0, 2]);
            test.verifySize(space.mean(@(x) [x; x.^2], EI = []), [0, 2]);
            test.verifySize(space.fit(@(x) [x; x.^2], EI = []), [0, 2]);
            probe = AssemblySelectionProbe(space);
            test.verifyEqual(probe.matrix(eye(3), testElements= []), sparse(space.NGlobalDofs, space.NGlobalDofs));
        end

        function selectedAssemblyRowsKeepTheirLocalIdentity(test)
            space = mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0, 1], 2), ...
                                                         mdemat.common.fem.orthotopeExpansion(1, 2));
            probe = AssemblySelectionProbe(space);
            local = reshape(1:9, 3, 3);
            matrix = probe.matrix(local, testElements= 2, testDofs= [3, 1], trialDofs= [2, 3]);
            expected = sparse(6, 6);
            expected([6, 4], [5, 6]) = local([3, 1], [2, 3]);
            test.verifyEqual(matrix, expected);
            vector = probe.vector(reshape(1:6, 3, 2), testElements= [2, 1], testDofs= [3, 1]);
            expected = sparse(6, 1);
            expected([6, 4, 3, 1]) = [3; 1; 6; 4];
            test.verifyEqual(vector, expected);
        end

        function graphProductsRetainLoopAndParallelEdgeIdentity(test)
            graph = mdemat.data.mesh.SeparableGraph({[0; 1], [0; 1; 2]}, ...
                                                    {[1, 1; 1, 2; 1, 2], [1, 2; 2, 3]});
            full = graph.full();
            test.verifyEqual(graph.NTotalEdges, 13);
            test.verifyEqual(full.NEdges, 13);
            test.verifyEqual(sum(full.Edges(:, 1) == full.Edges(:, 2)), 3);
            empty = mdemat.data.mesh.SeparableGraph({zeros(0, 1), [0; 1]}, {zeros(0, 2), [1, 2]});
            test.verifyEqual(empty.NTotalEdges, 0);
            test.verifySize(empty.full().Vertices, [0, 2]);
            test.verifyError(@() graph.full(maxVertices = 2), 'mdemat:data:mesh:SeparableGraph:ExpansionBudget');
        end

        function referenceDomainAndNeighborPointOrderAreExplicit(test)
            mesh = mdemat.data.mesh.Triangulation([0, 0; 2, 0; 0.5, 1; 2, 2], [1, 2, 3; 2, 4, 3]);
            test.verifyError(@() mdemat.common.fem.Space(mesh, ...
                                                                      mdemat.common.fem.orthotopeExpansion(2, 0)), ...
                             'mdemat:common:fem:DiscontinuousSpace:ReferenceDomainMismatch');
            space = mdemat.common.fem.Space(mesh, simplexElement());
            [values, reference, physical] = mdemat.common.fem.neighborTraceValues(space, 1, 1, 2, 2);
            source = mesh.collocate(space.Element.Flux(1).Nodes, 1);
            test.verifyEqual(physical, source, 'AbsTol', 1e-14);
            test.verifyEqual(mesh.collocate(reference, 2), source, 'AbsTol', 1e-14);
            test.verifyEqual(values, space.Element.Basis.eval(reference), 'AbsTol', 1e-14);
        end

        function periodicSelfNeighborRetainsTheOppositeFace(test)
            mesh = mdemat.data.mesh.Triangulation([0; 1], [1, 2]);
            mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh, [0, 1]));
            [neighbor, face] = mesh.findNeighborElements([1; 1], 1, 'wrap');
            test.verifyEqual(neighbor, [1; 1]);
            test.verifyEqual(face, [2; 2]);
            test.verifyEqual(mdemat.custom.dg.chooseFluxDirection(mesh), 1);
        end

        function periodicPairingIsReversibleAndTransactional(test)
            mesh = mdemat.data.mesh.Triangulation([0, 0; 1, 0; 1, 1; 0, 1], [1, 2, 3; 1, 3, 4]);
            mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh, [0, 1, 0, 1]));
            table = mesh.FaceToFaceTable;
            mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh, [0, 0; 1, 1]));
            test.verifyEqual(mesh.FaceToFaceTable, table);
            test.verifyEqual(nnz(table), 4);
            test.verifyEqual(table, table.');
            test.verifyError(@() mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh, [0, 1, 0, 1], 1)), ...
                             'mdemat:geometry:matchPeriodicFaces:InvalidPeriodicity');
            test.verifyEqual(mesh.FaceToFaceTable, table);
        end

    end
end

function element = simplexElement()
    geometry = mdemat.data.geometry.Simplex([0, 1, 0; 0, 0, 1]);
    basis = mdemat.data.function.Linear([0, 0; 1, 0; 0, 1], offset = [1; 0; 0]);
    approximator = mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='linear');
    volume = mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(2));
    volume.Nodes = [1 / 6, 2 / 3, 1 / 6; 1 / 6, 1 / 6, 2 / 3];
    volume.Weights = [1, 1, 1] / 6;
    flux = mdemat.common.integrate.Integrator.empty(1, 0);
    t = [0.2, 0.8];
    for face = 1:3
        rule = mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(2));
        vertices = geometry.Vertices(:, geometry.Faces{face});
        rule.Nodes = vertices(:, 1) + (vertices(:, 2) - vertices(:, 1)) * t;
        rule.Weights = repmat(norm(vertices(:, 2) - vertices(:, 1)) / 2, 1, 2);
        flux(face) = rule;
    end
    element = mdemat.common.fem.Element(geometry, approximator.Basis, volume, flux, representation=approximator.RepresentationType, mass=approximator.Mass, design=approximator.Design);
end
