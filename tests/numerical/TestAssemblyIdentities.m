classdef TestAssemblyIdentities < matlab.unittest.TestCase
    methods (Test)
        function componentAxesAndElementSubsets(testCase)
            mesh = mdemat.data.mesh.Grid({[-1, -0.7, 0.2, 1.5]});
            element = mdemat.common.fem.orthotopeExpansion(1, 2);
            space = mdemat.common.fem.Space(mesh, element);
            field = @(x) [2+3*x; -1+0.5*x];
            coefficients = space.fit(field);
            reference = [-0.4, 0.1, 0.35];
            points = mesh.collocate(reference);
            testCase.verifyEqual(space.eval(reference, coefficients), field(points).', ...
                'AbsTol', 3e-13);
            testCase.verifyEqual(space.feval(field, reference), field(points).', 'AbsTol', 2e-14);
            packed = @(x) [2+3*x, -1+0.5*x];
            legacy = @(x) [(2+3*x).', (-1+0.5*x).'];
            testCase.verifyEqual(space.fit(packed), coefficients, 'AbsTol', 3e-13);
            testCase.verifyEqual(space.fit(legacy), coefficients, 'AbsTol', 3e-13);
            selected = [3, 1];
            selectedPoints = mesh.collocate(reference, selected);
            expected = field(selectedPoints).';
            testCase.verifyEqual(space.eval(reference, coefficients, EI=selected), expected, ...
                'AbsTol', 3e-13);
            rows = reshape(space.dofIndices(selected),[],1);
            testCase.verifyEqual(space.eval(reference, coefficients(rows, :), EI=selected), ...
                expected, 'AbsTol', 3e-13);
            derivative = repelem(mesh.Spacings{1}(selected).', numel(reference), 1)*[3, 0.5];
            testCase.verifyEqual(space.diff(reference, coefficients, 1, EI=selected), ...
                derivative, 'AbsTol', 3e-13);
            testCase.verifyEqual(space.feval([-2; 4], reference), ...
                repmat([-2, 4], numel(points), 1));
            testCase.verifyEqual(space.feval(field, 0, EI=selected), ...
                field(mesh.collocate(0, selected)).', 'AbsTol', 2e-14);
        end

        function discreteIntegrationByPartsIncludesFaceMeasure(testCase)
            for dimension = 1:2
                element = mdemat.common.fem.orthotopeExpansion(dimension, 2);
                basis = element.Basis;
                values = element.Volume.Values;
                weights = element.Volume.Weights;
                normals = element.Geometry.OutwardNormals;
                for axis = 1:dimension
                    order = double((1:dimension) == axis);
                    derivative = basis.diff(element.Volume.Nodes, order);
                    volume = (derivative.*weights)*values.';
                    boundary = zeros(element.NDofs);
                    for face = 1:element.NFluxes
                        testCase.verifyEqual(sum(element.Flux(face).Weights), 1, ...
                            'AbsTol', 3e-14);
                        trace = element.Flux(face).Values;
                        boundary = boundary+normals(axis, face)* ...
                            (trace.*element.Flux(face).Weights)*trace.';
                    end
                    testCase.verifyEqual(volume+volume.', boundary, 'AbsTol', 3e-13);
                end
            end
        end

        function sourceProjectionAndMultiplicationAreComplexLinear(testCase)
            geometry = mdemat.data.geometry.Orthotope([-0.5, 0.5]);
            volume = mdemat.common.integrate.Integrator( ...
                mdemat.common.integrate.GaussLegendreRule(1));
            volume.setPoints(geometry, 3);
            basis = mdemat.data.function.Linear([0; 1+1i], offset=[1; 0]);
            approximation = mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='modal');
            approximation.Mass=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape(volume.Nodes,size(volume.Nodes,1),[])),volume.Weights);
            approximation.Design=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape(volume.Nodes,size(volume.Nodes,1),[])),volume.Weights);
            element = mdemat.common.fem.Element(geometry, approximation.Basis, volume, representation=approximation.RepresentationType, mass=approximation.Mass, design=approximation.Design);
            space = mdemat.common.fem.Space( ...
                mdemat.data.mesh.Grid({[-1, -0.2, 1.5]}), element);
            field = @(x) [2+(1+1i)*x; -1+2i*x];
            source = @(varargin) mdemat.common.fem.projectField(space,varargin{:});
            testCase.verifyEqual(full(source(field)), space.fit(field), ...
                'AbsTol', 3e-13);
            multiplier = @(varargin) mdemat.common.fem.multiplicationMatrix(space,varargin{:});
            testCase.verifyEqual(full(multiplier(@(x) ones(size(x)))), ...
                eye(space.NGlobalDofs), 'AbsTol', 3e-13);
        end

        function physicalErrorNormsOnANonuniformMesh(testCase)
            mesh = mdemat.data.mesh.Grid({[-2, -1.7, -0.2, 1, 3]});
            element = mdemat.common.fem.orthotopeExpansion(1, 1);
            space = mdemat.common.fem.Space(mesh, element);
            plan = mdemat.common.fem.samplingPlan(space,4);
            rows = numel(plan.Weights);
            report = mdemat.utils.analyze.weightedError(zeros(2,rows), ...
                repmat([2;3],1,rows),plan.Weights);
            testCase.verifyEqual([report.ComponentL1,report.ComponentL2,report.ComponentLInf].', ...
                [5; sqrt(5); 1]*[2, 3], 'AbsTol', 2e-13);
            globalIndices = reshape(space.dofIndices([]),[],1);
            incidence=mdemat.common.fem.incidentDofs(space,globalIndices);
            elements=incidence.Cells;local=incidence.LocalDofs;
            reconstructed = local+(elements-1)*space.NLocalDofs;
            testCase.verifyEqual(reconstructed, globalIndices);
        end

        function hermiteTemperatureUsesPhysicalVelocityNodes(testCase)
            for temperature = [0.4, 1, 2.3]
                element = mdemat.common.spm.hermiteSpace(1, 4, temperature=temperature);
                distribution = mdemat.data.function.Maxwellian(1, temperature=temperature);
                density = distribution.eval(element.Projection.Nodes);
                probabilityWeights = element.Projection.Weights.*density.^2;
                testCase.verifyEqual(sum(probabilityWeights), 1, 'AbsTol', 3e-14);
                testCase.verifyEqual(probabilityWeights*element.Projection.Nodes(:).^2, ...
                    temperature, 'AbsTol', 2e-13);
                values = element.Projection.Values;
                gram = (values.*element.Projection.Weights)*values.';
                testCase.verifyEqual(gram, eye(element.NDofs), 'AbsTol', 3e-12);
            end
        end
    end
end
