classdef TestFunctionContracts < matlab.unittest.TestCase
    methods (Test)
        function gramPreservesSmallPhysicalScaleAndComplexPhase(test)
            basis = mdemat.data.function.Linear(1e-8*(1+2i));
            approximation = mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='modal');
            approximation.Mass=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape([-1, 0, 1],size([-1, 0, 1],1),[])),[1, 4, 1]/3);approximation.Design=approximation.Mass;
            expected = 5e-16*2/3;
            test.verifyEqual(approximation.Mass, expected, RelTol=3e-15);
            test.verifyEqual(approximation.Design, expected, RelTol=3e-15);
            test.verifyEqual(approximation.solveMoments(expected*(2+3i)), 2+3i, AbsTol=2e-14);
        end
        function mixedBasisUnitsDoNotCreateAnArtificialRankDefect(test)
            basis = mdemat.data.function.Linear(diag([1, 1e-20]));
            approximation = mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='modal');
            points = [1, 1, -1, -1; 1, -1, 1, -1];
            approximation.Mass=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape(points,size(points,1),[])),ones(1, 4));approximation.Design=approximation.Mass;
            coefficients = [2; -3];
            test.verifyEqual(approximation.solveMoments([8; -12e-40]), coefficients, AbsTol=2e-14);
        end
        function coordinatePointBatchesRetainTheirHistoricalFlattenedOrder(test)
            approximation = mdemat.common.spm.SpectralSpace(mdemat.data.function.LegendreBasis(1),[],[],[],representation='nodal');
            points = reshape([-1, -0.5, 0.25, 1], 1, 2, 2);
            approximation.Design=approximation.Basis.eval(reshape(points,size(points,1),[])).';
            approximation.Mass=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape(points,size(points,1),[])),ones(1, 4));
            coefficients = [2; 3];
            test.verifyEqual(approximation.eval(points, coefficients), 2+3*reshape(points, 1, []), AbsTol=2e-15);
            test.verifyEqual(approximation.diff(points, coefficients, 1), 3*ones(1, 4), AbsTol=2e-15);
            test.verifyEqual(approximation.solveFunctionals((2+3*reshape(points, [], 1))), coefficients, AbsTol=2e-14);
        end
        function nodalLeastSquaresKeepsFieldsAndComplexCoefficients(test)
            approximation = mdemat.common.spm.SpectralSpace( ...
                mdemat.data.function.LegendreBasis(2),[],[],[],representation='nodal');
            x = [-1, -0.3, 0.2, 0.8, 1];
            approximation.Design=approximation.Basis.eval(reshape(x,size(x,1),[])).';
            coefficients = [1+2i, 3; -2, 0.5i; 0.7, -1];
            samples = [ones(size(x)); x; (3*x.^2-1)/2].'*coefficients;
            test.verifyEqual(approximation.solveFunctionals(samples), coefficients, AbsTol=2e-14);
            shaped = reshape(samples, 5, 1, 2);
            test.verifyEqual(approximation.solveFunctionals(shaped), ...
                reshape(coefficients, 3, 1, 2), AbsTol=2e-14);
            test.verifyError(@() approximation.solveFunctionals(samples.'), 'mdemat:linalg:RightHandSideShape');
        end
        function operatorInjectionInvalidatesFactorAndRankIsDiagnosed(test)
            approximation = mdemat.common.spm.SpectralSpace(mdemat.data.function.Linear(1),[],[],[],representation='nodal');
            approximation.Design = 2;
            test.verifyEqual(approximation.solveFunctionals(4), 2);
            approximation.Design = 4;
            test.verifyEqual(approximation.solveFunctionals(4), 1);
            approximation.Design = 0;
            test.verifyError(@() approximation.solveFunctionals(4), 'mdemat:linalg:RankDeficient');
            test.verifyTrue(rejectBasisAssignment(approximation));
            test.verifyEqual(approximation.Basis.eval(3), 3);
        end
        function cardinalExtremeCoordinatesPreservePartitionAndIdentity(test)
            basis = mdemat.data.function.CardinalKernelBasis([-realmax, -realmax/2]);
            test.verifyEqual(basis.eval(realmax), [3/7; 4/7], AbsTol=2e-13);
            test.verifyEqual(basis.eval(basis.Nodes), eye(2));
            test.verifyTrue(all(isfinite(basis.LogWeights)));
        end
        function modalMomentsAreNotNodalSamples(test)
            basis = mdemat.data.function.LegendreBasis(1);
            approximation = mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='modal');
            points = [-1, 0, 1]; weights = [1, 4, 1]/3;
            approximation.Mass=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape(points,size(points,1),[])),weights);approximation.Design=approximation.Mass;
            samples = (2-3*points).';
            moments = mdemat.common.integrate.sampleToMoments(samples,[ones(1,3);points],weights);
            test.verifyEqual(moments, [4; -2], AbsTol=2e-15);
            test.verifyEqual(approximation.solveFunctionals(moments), [2; -3], AbsTol=2e-14);
            test.verifyError(@() mdemat.common.integrate.sampleToMoments(ones(2,3),[ones(1,3);points],weights), ...
                'mdemat:integrate:SampleShape');
        end
        function separableCapacityFailsBeforeDenseOutput(test)
            basis = mdemat.data.function.SeparableFunction( ...
                factors={mdemat.data.function.LegendreBasis(2), mdemat.data.function.LegendreBasis(2)}, ...
                maxOutputBytes=100);
            test.verifyError(@() basis.eval({[0, 1], [0, 1]}), 'mdemat:approximation:OutputBudget');
        end
        function cartesianBudgetCountsEverySamplingAxisBeforeEvaluation(test)
            constant = mdemat.data.function.Constant(1, 1);
            limited = mdemat.data.function.SeparableFunction( ...
                factors={constant}, maxOutputBytes=64);
            points = reshape(0:15, 1, 1, 16);
            test.verifyError(@() limited.eval({points}), 'mdemat:approximation:OutputBudget');
            test.verifyError(@() limited.diff({points}, 1), 'mdemat:approximation:OutputBudget');
            enough = mdemat.data.function.SeparableFunction( ...
                factors={constant}, maxOutputBytes=256);
            test.verifyEqual(enough.eval({points}), ones(1, 16));
            test.verifyEqual(enough.diff({points}, 1), zeros(1, 16));
        end
        function cartesianPointProductRejectsInexactIndexCapacityBeforeExpansion(test)
            % Only 108 scalar input entries are needed to request 2^54 points.
            % The tiny byte budget is a second safety boundary if the integer
            % capacity check regresses; this test never needs a huge output.
            count = 54;
            factor = mdemat.data.function.Constant(1, 1+2i);
            product = mdemat.data.function.SeparableFunction( ...
                factors=repmat({factor}, 1, count), maxOutputBytes=64);
            points = repmat({single([0, 1])}, 1, count);
            actions = {@() product.eval(points), @() product.diff(points, ones(1, count))};
            for index = 1:numel(actions)
                failure = [];
                try
                    actions{index}();
                catch caught
                    failure = caught;
                end
                test.assertClass(failure, 'MException');
                test.verifyEqual(failure.identifier, 'mdemat:approximation:OutputBudget');
                test.verifySubstring(failure.message, 'exact integer capacity');
            end
        end

        function cartesianBatchesRetainPointOrderAndValidateAllFactors(test)
            first = mdemat.data.function.Linear([1, 2]);
            second = mdemat.data.function.Linear(3);
            product = mdemat.data.function.SeparableFunction(factors={first, second});
            x = reshape(1:8, 2, 2, 2); y = reshape([2, 4, 7], 1, 1, 3);
            expected = kron(first.eval(reshape(x, 2, [])), second.eval(reshape(y, 1, [])));
            test.verifyEqual(product.eval({x, y}), expected);
            test.verifyEqual(product.diff({x, y}, [1, 0, 1]), ...
                kron(ones(1, 4), 3*ones(1, 3)));
            test.verifySize(product.eval({zeros(2, 0, 3), y}), [1, 0]);
            test.verifyError(@() product.eval({zeros(2, 0), zeros(2, 3)}), ...
                'mdemat:data:function:Function:InvalidInput');
            test.verifyError(@() product.eval({uint8(zeros(2, 1)), y}), ...
                'mdemat:data:function:Function:InvalidInput');
        end
    end
end
function rejected = rejectBasisAssignment(approximation)
rejected = false;
try, approximation.Basis = mdemat.data.function.Linear(2); catch, rejected = true; end
end
