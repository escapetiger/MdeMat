classdef TestComplexGalerkinGauge < matlab.unittest.TestCase
    %TESTCOMPLEXGALERKINGAUGE Check basis covariance, not just complex storage.
    methods (Test)
        function physicalFieldsAndAllWeakOperatorsRespectAUnitaryPhase(testCase)
            for modal = [false, true]
                [realSpace, phaseSpace] = TestComplexGalerkinGauge.spaces(modal, false, false);
                field = @(x) x(1, :).^2+0.3*x(1, :)+0.7;
                original = realSpace.fit(field);
                changed = phaseSpace.fit(field);
                testCase.verifyEqual(changed, -1i*original, 'AbsTol', 2e-12);
                nodes = realSpace.Element.Volume.Nodes;
                testCase.verifyEqual(phaseSpace.eval(nodes, changed), ...
                    realSpace.eval(nodes, original), 'AbsTol', 2e-12);
                testCase.verifyEqual(phaseSpace.Element.Mass, ...
                    realSpace.Element.Mass, 'AbsTol', 2e-12);

                penalty = {'boundary', 'right'; 'left', ''};
                old = mdemat.custom.dg.AdjointAssembly(realSpace, 'dirichlet', penalty);
                new = mdemat.custom.dg.AdjointAssembly(phaseSpace, 'dirichlet', penalty);
                for callback = [false, true]
                    if callback, coefficient = @(x) 2+0*x(1, :); else, coefficient = 2; end
                    a = old.assemblePair(coefficient);
                    b = new.assemblePair(coefficient);
                    TestComplexGalerkinGauge.compareBlocks(testCase, b, a, 1);
                    a = old.assembleBoundaryPair(coefficient, field);
                    b = new.assembleBoundaryPair(coefficient, field);
                    TestComplexGalerkinGauge.compareBlocks(testCase, b, a, -1i);
                end
                weak = new.assemblePair(1);
                boundary = new.assembleBoundaryPair(1, field);
                gradient = weak{2, 1}{1}*changed+boundary{2, 1}{1};
                testCase.verifyEqual(phaseSpace.eval(nodes, gradient), ...
                    phaseSpace.feval(@(x) 2*x(1, :)+0.3, nodes), 'AbsTol', 1e-11);

                old = mdemat.custom.dg.UpwindAssembly(realSpace, 'dirichlet');
                new = mdemat.custom.dg.UpwindAssembly(phaseSpace, 'dirichlet');
                testCase.verifyEqual(full(new.assembleMatrix(1)), full(old.assembleMatrix(1)), 'AbsTol', 1e-11);
                testCase.verifyEqual(full(new.assembleVector(1, 1, field)), ...
                    -1i*full(old.assembleVector(1, 1, field)), 'AbsTol', 1e-11);

                old = mdemat.custom.dg.EllipticAssembly(realSpace, 'dirichlet', penalty);
                new = mdemat.custom.dg.EllipticAssembly(phaseSpace, 'dirichlet', penalty);
                testCase.verifyEqual(full(new.assembleMatrix(1)), full(old.assembleMatrix(1)), 'AbsTol', 1e-11);
                testCase.verifyEqual(full(new.assembleVector(1, field)), ...
                    -1i*full(old.assembleVector(1, field)), 'AbsTol', 1e-11);

                old = mdemat.custom.dg.WeightedAdjointAssembly(realSpace, 'dirichlet', penalty);
                new = mdemat.custom.dg.WeightedAdjointAssembly(phaseSpace, 'dirichlet', penalty);
                weight = @(x) exp(0.2*x(1, :));
                derivative = @(x) 0.2*exp(0.2*x(1, :));
                a = old.assembleWeightedPair(1, weight, dWeight=derivative);
                b = new.assembleWeightedPair(1, weight, dWeight=derivative);
                TestComplexGalerkinGauge.compareBlocks(testCase, b, a, 1);
                TestComplexGalerkinGauge.compareBlocks(testCase, ...
                    new.assembleWeightedBoundaryPair(1, weight, field), old.assembleWeightedBoundaryPair(1, weight, field), -1i);
            end
        end

        function nonuniformPhysicalGaugeAndManufacturedSolutionAreCovariant(testCase)
            [~, space] = TestComplexGalerkinGauge.spaces(false, false, true);
            source = @(varargin) mdemat.common.fem.projectField(space,varargin{:});
            assembly = mdemat.custom.dg.EllipticAssembly(space, 'periodic', ...
                {'boundary', 'right'; 'left', ''});
            matrix = -assembly.assembleMatrix(1);
            force = source(@(x) -2+12*x(1, :)-12*x(1, :).^2);
            [matrix, force] = assembly.forceCompletion(matrix, force);
            packed = matrix\force;
            values = space.eval(space.Element.Volume.Nodes, packed(1:end-1));
            exact = space.feval(@(x) x(1, :).^2.*(1-x(1, :)).^2-1/30, space.Element.Volume.Nodes);
            testCase.verifyEqual(values, exact, 'AbsTol', 2e-10);
            testCase.verifyEqual(space.integrationWeights().'*packed(1:end-1), 0, 'AbsTol', 1e-12);
        end

        function semiLagrangianTransferAndInflowRespectTheSamePhase(testCase)
            [realSpace, phaseSpace] = TestComplexGalerkinGauge.spaces(false, true, false);
            for boundary = ["periodic", "dirichlet"]
                old = mdemat.custom.sldg.SemiLagrangianAssembly(realSpace, char(boundary));
                new = mdemat.custom.sldg.SemiLagrangianAssembly(phaseSpace, char(boundary));
                testCase.verifyEqual(full(new.assembleMatrix(-1, 0.15, 0)), ...
                    full(old.assembleMatrix(-1, 0.15, 0)), 'AbsTol', 1e-11);
                callback = @(x, varargin) 1+x(1, :);
                testCase.verifyEqual(full(new.assembleVector(-1, 0.15, 0, callback)), ...
                    -1i*full(old.assembleVector(-1, 0.15, 0, callback)), 'AbsTol', 1e-11);
            end
        end
    end

    methods (Static, Access = private)
        function compareBlocks(testCase, actual, expected, phase)
            for row = 1:2
                for column = 1:2
                    if row == 2 && column == 2, continue; end
                    testCase.verifyEqual(full(actual{row, column}{1}), ...
                        phase*full(expected{row, column}{1}), 'AbsTol', 2e-11);
                end
            end
        end

        function [original, changed] = spaces(modal, semiLagrangian, nonuniform)
            if nonuniform
                mesh = mdemat.data.mesh.Grid({[0, 0.12, 0.6, 1]});
                count = 5;
            else
                mesh = mdemat.data.mesh.Grid.uniform([0, 1], 4);
                count = 3;
            end
            if semiLagrangian
                base = mdemat.common.fem.orthotopeExpansion(1, count-1, representation="nodal");
            elseif modal
                base = mdemat.common.fem.orthotopeExpansion(1, count-1);
            else
                base = mdemat.common.fem.orthotopeExpansion(1, count-1, representation="nodal");
            end
            original = mdemat.common.fem.Space(mesh, base);
            phase = PhaseBasis(base.Basis, 1i);
            volume = base.Volume.copy();
            flux = arrayfun(@(index) base.Flux(index).copy(), 1:base.NFluxes);
            if modal
                approximator = mdemat.common.spm.SpectralSpace(phase,[],[],[],representation='modal');
                approximator.Mass=mdemat.common.integrate.weightedGram(approximator.Basis.eval(reshape(volume.Nodes,size(volume.Nodes,1),[])),volume.Weights);
                approximator.Design=mdemat.common.integrate.weightedGram(approximator.Basis.eval(reshape(volume.Nodes,size(volume.Nodes,1),[])),volume.Weights);
            else
                approximator = mdemat.common.spm.SpectralSpace(phase,[],[],[],representation='nodal');
                approximator.Mass=mdemat.common.integrate.weightedGram(approximator.Basis.eval(reshape(volume.Nodes,size(volume.Nodes,1),[])),volume.Weights);
                approximator.Design=approximator.Basis.eval(reshape(volume.Nodes,size(volume.Nodes,1),[])).';
            end
            element = mdemat.common.fem.Element(base.Geometry, approximator.Basis, volume, flux, representation=approximator.RepresentationType, mass=approximator.Mass, design=approximator.Design);
            changed = mdemat.common.fem.Space(mesh, element);
        end
    end
end
