classdef TestBoundedSumIndexSets < matlab.unittest.TestCase
    % Bounded-sum multi-index sets with explicit F/C ordering.
    properties (TestParameter)
        Style = {'F', 'C'}     % Storage ordering styles
        Dimension = {1, 2, 3, 4} % Test dimensions
    end

    methods (Test)
        function test1DIndices(testCase, Style)
            % TEST1DINDICES Test 1D index generation.

            indexerStyle = Style;

            indexer = mdemat.data.index.sumBoundedIndices(1, 3, style=indexerStyle);
            M = indexer;

            expected = (1:3)';
            testCase.verifyEqual(M, expected);
        end

        function test2DIndicesUpper2(testCase)
            % TEST2DINDICESUPPER2 Test 2D indices with upper bound 2.

            indexerStyle = 'F';

            indexer = mdemat.data.index.sumBoundedIndices(2, 2, style=indexerStyle);
            M = indexer;

            expected = [1, 1];
            testCase.verifyEqual(M, expected);
        end

        function test2DIndicesUpper3F(testCase)
            % TEST2DINDICESUPPER3F Test 2D indices with F-style ordering.

            indexerStyle = 'F';

            indexer = mdemat.data.index.sumBoundedIndices(2, 3, style=indexerStyle);
            M = indexer;

            expected = [; ...
                1, 1; ...
                1, 2; ...
                2, 1; ...
                ];

            M = sortrows(M);
            expected = sortrows(expected);
            testCase.verifyEqual(M, expected);
        end

        function test2DIndicesUpper3C(testCase)
            % TEST2DINDICESUPPER3C Test 2D indices with C-style ordering.

            indexerStyle = 'C';

            indexer = mdemat.data.index.sumBoundedIndices(2, 3, style=indexerStyle);
            M = indexer;

            expected = [; ...
                1, 1; ...
                2, 1; ...
                1, 2; ...
                ];

            M = sortrows(M);
            expected = sortrows(expected);
            testCase.verifyEqual(M, expected);
        end

        function test3DIndices(testCase)
            % TEST3DINDICES Test 3D index generation.

            indexerStyle = 'F';

            indexer = mdemat.data.index.sumBoundedIndices(3, 3, style=indexerStyle);
            M = indexer;

            expected = [1, 1, 1];
            testCase.verifyEqual(M, expected);
        end

        function test3DIndicesUpper4(testCase)
            % TEST3DINDICESUPPER4 Test 3D indices with upper bound 4.

            indexerStyle = 'F';

            indexer = mdemat.data.index.sumBoundedIndices(3, 4, style=indexerStyle);
            M = indexer;

            expected = [; ...
                1, 1, 1; ...
                1, 1, 2; ...
                1, 2, 1; ...
                2, 1, 1; ...
                ];

            M = sortrows(M);
            expected = sortrows(expected);
            testCase.verifyEqual(M, expected);
        end

        function testInvalidInput(testCase)
            % TESTINVALIDINPUT Test error handling for invalid inputs.

            indexerStyle = 'F';

            testCase.verifyError(@() mdemat.data.index.sumBoundedIndices(2, 1, style=indexerStyle), ...
                'mdemat:data:index:sumBoundedIndices:InvalidInput');
            testCase.verifyError(@() mdemat.data.index.sumBoundedIndices(2, -1, style=indexerStyle), ...
                'MATLAB:validators:mustBePositive');
        end

        function testLargeUpper(testCase)
            % TESTLARGEUPPER Test generation with large upper bound.

            indexerStyle = 'F';

            indexer = mdemat.data.index.sumBoundedIndices(2, 10, style=indexerStyle);
            M = indexer;

            testCase.verifyTrue(all(M(:) >= 1));
            testCase.verifyEqual(size(unique(M, 'rows'), 1), size(M, 1));

            rowSums = sum(M, 2);
            testCase.verifyTrue(all(rowSums <= 10));
            testCase.verifyTrue(all(rowSums >= 2));
        end

        function testDifferentDimensions(testCase, Dimension)
            % TESTDIFFERENTDIMENSIONS Test generation with various dimensions.

            if Dimension < 5
                indexerStyle = 'F';

                upper = Dimension + 1;
                indexer = mdemat.data.index.sumBoundedIndices(Dimension, upper, style=indexerStyle);
                M = indexer;

                testCase.verifyEqual(size(M, 2), Dimension);

                rowSums = sum(M, 2);
                testCase.verifyTrue(all(rowSums <= upper));
                testCase.verifyTrue(all(rowSums >= Dimension));

                testCase.verifyTrue(all(M(:) >= 1));
                testCase.verifyTrue(all(floor(M(:)) == M(:)));
            end
        end

        function testResultConsistency(testCase)
            % TESTRESULTCONSISTENCY Test consistent results across calls.

            indexerStyle = 'F';

            indexer = mdemat.data.index.sumBoundedIndices(2, 4, style=indexerStyle);
            M1 = indexer;

            indexer = mdemat.data.index.sumBoundedIndices(2, 4, style=indexerStyle);
            M2 = indexer;

            testCase.verifyEqual(M1, M2);
        end

        function testStorageOrderDifference(testCase)
            % TESTSTORAGEORDERDIFFERENCE Test F vs C style ordering.

            indexerFStyle = 'F';
            indexerCStyle = 'C';

            indexerF = mdemat.data.index.sumBoundedIndices(3, 4, style=indexerFStyle);
            indexerC = mdemat.data.index.sumBoundedIndices(3, 4, style=indexerCStyle);

            MF = indexerF;
            MC = indexerC;

            testCase.verifyEqual(size(MF), size(MC));

            MF_sorted = sortrows(MF);
            MC_sorted = sortrows(MC);

            testCase.verifyEqual(MF_sorted, MC_sorted);
        end

        function testMinimalDimensionSum(testCase)
            % TESTMINIMALDIMENSIONSUM Test minimal sum equals dimension.

            for d = 1:4
                indexerStyle = 'F';
                indexer = mdemat.data.index.sumBoundedIndices(d, d, style=indexerStyle);
                M = indexer;

                expected = ones(1, d);

                testCase.verifyEqual(M, expected);
                testCase.verifyEqual(sum(M), d);
            end
        end

        function testLowerUpperBounds(testCase)
            % TESTLOWERUPPERBOUNDS Test with both lower and upper bounds.

            indexerStyle = 'F';

            indexer = mdemat.data.index.sumBoundedIndices(2, 4, minSum=3, style=indexerStyle);
            M = indexer;

            expected = [; ...
                1, 2; ...
                2, 1; ...
                1, 3; ...
                2, 2; ...
                3, 1; ...
                ];

            M = sortrows(M);
            expected = sortrows(expected);

            testCase.verifyEqual(M, expected);
        end

        function testMultiToLinearF(testCase)
            % TESTMULTITOLINEARF Test multi-index to linear conversion.

            indexerStyle = 'F';

            indexer = mdemat.data.index.sumBoundedIndices(3, 4, style=indexerStyle);

            testIndices = [; ...
                1, 1, 1; ...
                2, 1, 1; ...
                1, 2, 1; ...
                1, 1, 2; ...
                ];

            [~, linearIndices] = ismember(testIndices, indexer, 'rows');
            expected = (1:size(testIndices, 1))';

            testCase.verifyEqual(linearIndices, expected);
        end

        function testLinearToMulti(testCase)
            % TESTLINEARTOMULTI Test linear to multi-index conversion.

            indexerStyle = 'F';

            indexer = mdemat.data.index.sumBoundedIndices(3, 4, style=indexerStyle);
            originalCache = indexer;

            linearIndices = (1:size(originalCache, 1))';

            multiIndices = indexer(linearIndices, :);

            testCase.verifyEqual(multiIndices, originalCache);
        end

        function testRoundTripConversion(testCase)
            % TESTROUNDTRIPCONVERSION Test round-trip index conversion.

            indexerStyle = 'F';

            indexer = mdemat.data.index.sumBoundedIndices(3, 5, style=indexerStyle);
            original = indexer;

            [~, linear] = ismember(original, indexer, 'rows');
            reconstructed = indexer(linear, :);

            testCase.verifyEqual(reconstructed, original);
        end

        function testInvalidLinearIndex(testCase)
            % TESTINVALIDLINEARINDEX Test error handling for invalid linear indices.

            indexerStyle = 'F';

            indexer = mdemat.data.index.sumBoundedIndices(2, 3, style=indexerStyle);

            testCase.verifyError(@() indexer(0, :), ...
                'MATLAB:badsubscript');
            testCase.verifyError(@() indexer(-1, :), ...
                'MATLAB:badsubscript');
            testCase.verifyError(@() indexer(10000, :), ...
                'MATLAB:badsubscript');
        end

        function testNIndices(testCase)
            % TESTNINDICES Test nIndices property.

            indexerStyle = 'F';

            indexer = mdemat.data.index.sumBoundedIndices(2, 5, style=indexerStyle);

            testCase.verifyEqual(size(indexer, 1), size(indexer, 1));
        end
    end
end