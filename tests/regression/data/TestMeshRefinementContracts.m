classdef TestMeshRefinementContracts < matlab.unittest.TestCase
    % Mesh generation belongs to common; restored topology remains physical.
    methods (Test)
        function matchingIsPureAndCommitIsTransactional(test)
            mesh = squareMesh();
            record = mdemat.common.geometry.matchPeriodicFaces(mesh, [0, 1, 0, 1], 1e-12);
            test.verifyEqual(nnz(mesh.FaceToFaceTable), 0);
            test.verifyEqual(nnz(record.FaceMap), 4);
            test.verifyEqual(record.FaceMap, record.FaceMap.');
            mesh.setPeriodicity(record);
            before = mesh.Periodicity;
            bad = record;
            bad.FaceMap = bad.FaceMap+speye(mesh.NFaces);
            test.verifyError(@() mesh.setPeriodicity(bad), ...
                'mdemat:data:mesh:Triangulation:InvalidPeriodicity');
            test.verifyEqual(mesh.FaceToFaceTable, record.FaceMap);
            test.verifyEqual(mesh.Periodicity, before);
            bad = record;
            bad.Bounds = [0; 2; 0; 1];
            test.verifyError(@() mesh.setPeriodicity(bad), ...
                'mdemat:data:mesh:Triangulation:InvalidPeriodicity');
            test.verifyEqual(mesh.Periodicity, before);
        end

        function versionTwoRetainsPeriodicRefinementDefinition(test)
            mesh = squareMesh();
            mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces( ...
                mesh, [0, 1, 0, 1], 1e-12));
            descriptor = mdemat.custom.execution.State.describeRepresentation(mesh);
            test.verifyEqual(descriptor.schemaVersion, 2);
            restored = mdemat.custom.execution.State.restoreRepresentation(descriptor);
            test.verifyEqual(restored.Periodicity, mesh.Periodicity);
            direct = mdemat.common.geometry.refineMesh(mesh, 2);
            restart = mdemat.common.geometry.refineMesh(restored, 2);
            test.verifyEqual(restart.Vertices, direct.Vertices);
            test.verifyEqual(restart.Elements, direct.Elements);
            test.verifyEqual(restart.FaceToFaceTable, direct.FaceToFaceTable);
            test.verifyEqual(nnz(restart.FaceToFaceTable), 16);
            test.verifyEqual(restart.VertexToVertexTables, direct.VertexToVertexTables);
            test.verifyEqual(restart.Periodicity, mesh.Periodicity);
            test.verifyEqual(sum(restart.computeElementJacobianDeterminants())/2, 1, AbsTol=1e-14);
            second = mdemat.custom.execution.State.restoreRepresentation(mdemat.custom.execution.State.describeRepresentation(restart));
            test.verifyEqual(second.FaceToFaceTable, restart.FaceToFaceTable);
            test.verifyEqual(second.Periodicity, restart.Periodicity);
        end

        function numericLeafAndFiniteElementRecordsRetainPeriodicDefinition(test)
            mesh = squareMesh();
            mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces( ...
                mesh, [0, 1, 0, 1], 1e-12));
            descriptor = mdemat.data.mesh.describeRepresentation(mesh);
            leaf = mdemat.data.mesh.restoreRepresentation(descriptor);
            test.verifyEqual(leaf.Periodicity, mesh.Periodicity);
            direct = mdemat.common.geometry.refineMesh(mesh, 1);
            restarted = mdemat.common.geometry.refineMesh(leaf, 1);
            test.verifyEqual(restarted.Vertices, direct.Vertices);
            test.verifyEqual(restarted.FaceToFaceTable, direct.FaceToFaceTable);

            space = mdemat.common.fem.Space(mesh, ...
                mdemat.common.fem.lagrangeElement('triangle', 1));
            record = mdemat.common.fem.describeSpace(space);
            fixture = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            for extension = ["mat", "json"]
                file = fullfile(fixture.Folder, "periodic-space."+extension);
                mdemat.utils.io.writeRecord(file, record);
                restored = mdemat.common.fem.restoreSpace(mdemat.utils.io.readRecord(file));
                test.verifyEqual(restored.Mesh.Periodicity, mesh.Periodicity);
                test.verifyEqual(restored.DofMap, space.DofMap);
                refined = mdemat.common.geometry.refineMesh(restored.Mesh, 1);
                test.verifyEqual(refined.Periodicity, direct.Periodicity);
                test.verifyEqual(refined.VertexToVertexTables, direct.VertexToVertexTables);
                test.verifyEqual(refined.FaceToFaceTable, direct.FaceToFaceTable);
            end
        end

        function numericPeriodicDefinitionsRejectInvalidGeometryBeforeCommit(test)
            mesh = squareMesh();
            mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh, [0, 1, 0, 1]));
            record = mdemat.data.mesh.describeRepresentation(mesh);
            bad = record; bad.data.periodicity.Bounds = [0; 2; 0; 1];
            test.verifyError(@() mdemat.data.mesh.restoreRepresentation(bad), ...
                'mdemat:persistence:InvalidDescriptor');
            bad = record; bad.data.periodicity.Tolerance = 0;
            test.verifyError(@() mdemat.data.mesh.restoreRepresentation(bad), ...
                'mdemat:persistence:InvalidDescriptor');
            bad = record; bad.data.facePeriodicity(1, 1) = 1;
            test.verifyError(@() mdemat.data.mesh.restoreRepresentation(bad), ...
                'mdemat:persistence:InvalidDescriptor');
            test.verifyEqual(mesh.Periodicity.Bounds, [0; 1; 0; 1]);
        end

        function legacyRelationsRequireExplicitDefinitionBeforeRefinement(test)
            mesh = squareMesh();
            mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh, [0, 1, 0, 1]));
            descriptor = mdemat.custom.execution.State.describeRepresentation(mesh);
            descriptor.schemaVersion = 1;
            descriptor.data = rmfield(descriptor.data, 'periodicity');
            legacy = mdemat.custom.execution.State.restoreRepresentation(descriptor);
            test.verifyEqual(legacy.FaceToFaceTable, mesh.FaceToFaceTable);
            test.verifyEmpty(legacy.Periodicity.Bounds);
            test.verifyEqual(mdemat.common.geometry.refineMesh(legacy, 0), legacy);
            test.verifyError(@() mdemat.common.geometry.refineMesh(legacy, 1), ...
                'mdemat:geometry:refineMesh:MissingPeriodicityDefinition');
            refined = mdemat.common.geometry.refineMesh(legacy, 1, periodicity=mesh.Periodicity);
            direct = mdemat.common.geometry.refineMesh(mesh, 1);
            test.verifyEqual(refined.FaceToFaceTable, direct.FaceToFaceTable);
            test.verifyEqual(nnz(refined.FaceToFaceTable), 8);
            test.verifyEmpty(legacy.Periodicity.Bounds);
            inconsistent = struct('Bounds', [0; 3; 0; 3], 'Tolerance', 1e-12);
            test.verifyError(@() mdemat.common.geometry.refineMesh(legacy, 1, ...
                periodicity=inconsistent), 'mdemat:geometry:refineMesh:InconsistentPeriodicity');
        end

        function savedDefinitionAndMapsCannotDisagree(test)
            mesh = squareMesh();
            mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh, [0, 1, 0, 1]));
            bad = mdemat.custom.execution.State.describeRepresentation(mesh);
            bad.data.facePeriodicity = sparse(mesh.NFaces, mesh.NFaces);
            test.verifyError(@() mdemat.custom.execution.State.restoreRepresentation(bad), ...
                'mdemat:persistence:InvalidDescriptor');
            bad = mdemat.custom.execution.State.describeRepresentation(mesh);
            bad.data.periodicity.Bounds = [0; 2; 0; 2];
            test.verifyError(@() mdemat.custom.execution.State.restoreRepresentation(bad), ...
                'mdemat:persistence:InvalidDescriptor');
            plain = squareMesh();
            descriptor = mdemat.custom.execution.State.describeRepresentation(plain);
            descriptor.schemaVersion = 1;
            descriptor.data = rmfield(descriptor.data, 'periodicity');
            restored = mdemat.custom.execution.State.restoreRepresentation(descriptor);
            refined = mdemat.common.geometry.refineMesh(restored, 1);
            test.verifyEqual(refined.NElements, 8);
            test.verifyEqual(nnz(refined.FaceToFaceTable), 0);
        end

        function gridAndSimplexRefinementPreserveGeometryAndBudgets(test)
            grid = mdemat.data.mesh.Grid({[0, 0.2, 1], [-1, 2]});
            refined = mdemat.common.geometry.refineMesh(grid, 1);
            test.verifyEqual(refined.Vertices{1}, [0, 0.1, 0.2, 0.6, 1], AbsTol=eps);
            test.verifyEqual(refined.Vertices{2}, [-1, 0.5, 2]);
            affine = mdemat.data.mesh.Grid.uniform([1e16, 1e16+32], 8);
            refined = mdemat.common.geometry.refineMesh(affine, 1);
            test.verifyTrue(refined.IsUniform);
            test.verifyEqual(refined.computeElementJacobians(), 2*ones(1, 1, 16));
            test.verifyEqual(refined.BBox, affine.BBox);
            tetra = mdemat.data.mesh.Triangulation([zeros(1, 3); eye(3)], 1:4);
            refined = mdemat.common.geometry.refineMesh(tetra, 2);
            test.verifyEqual(refined.NElements, 64);
            test.verifyGreaterThan(min(refined.computeElementJacobianDeterminants()), 0);
            test.verifyEqual(sum(refined.computeElementJacobianDeterminants())/6, 1/6, AbsTol=1e-14);
            vertices = refined.findElementVertices();
            centers = reshape(mean(vertices, 2), 3, []);
            test.verifyTrue(all(centers >= 0, 'all'));
            test.verifyTrue(all(sum(centers, 1) <= 1+8*eps));
            test.verifyError(@() mdemat.common.geometry.refineMesh(grid, 100), ...
                'mdemat:geometry:refineMesh:Capacity');
            test.verifyError(@() mdemat.common.geometry.refineMesh(tetra, 100), ...
                'mdemat:geometry:refineMesh:Capacity');
        end

        function restoredRefinedPeriodicFluxPreservesConstantAndMass(test)
            mesh = squareMesh();
            mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh, [0, 1, 0, 1]));
            restored = mdemat.custom.execution.State.restoreRepresentation(mdemat.custom.execution.State.describeRepresentation(mesh));
            direct = mdemat.common.geometry.refineMesh(mesh, 1);
            restarted = mdemat.common.geometry.refineMesh(restored, 1);
            operators = cell(1, 2);
            for index = 1:2
                if index == 1, current = direct; else, current = restarted; end
                element = simplexElement();
                space = mdemat.common.fem.Space(current, element);
                assembly = mdemat.custom.dg.UpwindAssembly(space, 'periodic');
                operator = assembly.assembleMatrix([0.7; -0.4]);
                constant = repmat([1; 0; 0], current.NElements, 1);
                moment = element.Volume.Values*element.Volume.Weights(:);
                mass = reshape(moment*current.computeElementJacobianDeterminants().', [], 1);
                test.verifyEqual(mass.'*constant, 1, AbsTol=2e-14);
                test.verifyLessThan(norm(operator*constant, Inf), 5e-12);
                test.verifyLessThan(norm(mass.'*operator, Inf), 5e-12);
                values = sin((1:numel(constant)).');
                next = values-0.001*(operator*values);
                test.verifyEqual(mass.'*next, mass.'*values, AbsTol=5e-14);
                operators{index} = operator;
            end
            test.verifyEqual(operators{1}, operators{2});
        end
    end
end

function mesh = squareMesh()
mesh = mdemat.data.mesh.Triangulation([0, 0; 1, 0; 1, 1; 0, 1], [1, 2, 3; 1, 3, 4]);
end

function element = simplexElement()
% Exact degree-two triangle quadrature and degree-three face quadrature.
geometry = mdemat.data.geometry.Simplex([0, 1, 0; 0, 0, 1]);
basis = mdemat.data.function.Linear([0, 0; 1, 0; 0, 1], offset=[1; 0; 0]);
approximation = mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='modal');
volume = mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(2));
volume.Nodes = [1/6, 2/3, 1/6; 1/6, 1/6, 2/3];
volume.Weights = [1, 1, 1]/6;
approximation.Mass=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape(volume.Nodes,size(volume.Nodes,1),[])),volume.Weights);
approximation.Design=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape(volume.Nodes,size(volume.Nodes,1),[])),volume.Weights);
flux = mdemat.common.integrate.Integrator.empty(1, 0);
points = 0.5+[-1, 1]/(2*sqrt(3));
for face = 1:3
    rule = mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(2));
    vertices = geometry.Vertices(:, geometry.Faces{face});
    rule.Nodes = vertices(:, 1)+(vertices(:, 2)-vertices(:, 1))*points;
    rule.Weights = repmat(norm(vertices(:, 2)-vertices(:, 1))/2, 1, 2);
    flux(face) = rule;
end
element = mdemat.common.fem.Element(geometry, approximation.Basis, volume, flux, representation=approximation.RepresentationType, mass=approximation.Mass, design=approximation.Design);
end
