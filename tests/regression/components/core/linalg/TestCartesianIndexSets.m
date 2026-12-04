classdef TestCartesianIndexSets < matlab.unittest.TestCase
    % Cartesian box multi-index sets with explicit F/C ordering.
    properties (TestParameter)
        Style = {'F', 'C'}   % Storage ordering styles
        Dimension = {1, 2, 3} % Test dimensions
        Upper = {1, 2, 3}    % Test upper bounds
    end
    
    methods (Test)
        function test1DIndices(testCase, Style)
            % TEST1DINDICES Test 1D index generation.

            indexerStyle = Style;
            
            indexer = mdemat.data.index.boxIndices(1, 3, style=indexerStyle);
            M = indexer;
            
            expected = (1:3)';
            testCase.verifyEqual(M, expected);
        end
        
        function test2DIndicesF(testCase)
            % TEST2DINDICESF Test 2D indices with F-style ordering.

            indexerStyle = 'F';
            
            indexer = mdemat.data.index.boxIndices(2, 2, style=indexerStyle);
            M = indexer;
            
            expected = [
                1, 1;
                2, 1;
                1, 2;
                2, 2
            ];
            
            M = sortrows(M);
            expected = sortrows(expected);
            testCase.verifyEqual(M, expected);
        end
        
        function test2DIndicesC(testCase)
            % TEST2DINDICESC Test 2D indices with C-style ordering.

            indexerStyle = 'C';
            
            indexer = mdemat.data.index.boxIndices(2, 2, style=indexerStyle);
            M = indexer;
            
            expected = [
                1, 1;
                1, 2;
                2, 1;
                2, 2
            ];
            
            M = sortrows(M);
            expected = sortrows(expected);
            testCase.verifyEqual(M, expected);
        end
        
        function test3DIndices(testCase)
            % TEST3DINDICES Test 3D index generation.

            indexerStyle = 'F';
            
            indexer = mdemat.data.index.boxIndices(3, 2, style=indexerStyle);
            M = indexer;
            
            testCase.verifyEqual(size(M), [8, 3]);
            testCase.verifyTrue(all(M(:) >= 1 & M(:) <= 2));
            
            expectedIndices = [1, 2];
            [X, Y, Z] = ndgrid(expectedIndices, expectedIndices, expectedIndices);
            expected = [X(:), Y(:), Z(:)];
            
            M = sortrows(M);
            expected = sortrows(expected);
            testCase.verifyEqual(M, expected);
        end
        
        function testInvalidInput(testCase)
            % TESTINVALIDINPUT Test error handling for invalid inputs.

            indexerStyle = 'F';
            
            testCase.verifyError(@() mdemat.data.index.boxIndices(2, -1, style=indexerStyle), ...
                'MATLAB:validators:mustBePositive');
            testCase.verifyError(@() mdemat.data.index.boxIndices(2, 0, style=indexerStyle), ...
                'MATLAB:validators:mustBePositive');
        end
        
        function testMemoryAdaptation(testCase)
            % TESTMEMORYADAPTATION Test memory scaling with different sizes.

            indexerStyle = 'F';
            
            indexer = mdemat.data.index.boxIndices(3, 2, style=indexerStyle);
            M_small = indexer;
            testCase.verifyEqual(size(M_small), [2^3, 3]);
            
            indexer = mdemat.data.index.boxIndices(3, 3, style=indexerStyle);
            M_medium = indexer;
            testCase.verifyEqual(size(M_medium), [3^3, 3]);
            testCase.verifyTrue(all(M_medium(:) >= 1 & M_medium(:) <= 3));
        end
        
        function testAllSizeCombinations(testCase, Dimension, Upper, Style)
            % TESTALLSIZECOMBINATIONS Test various dimension/upper combinations.

            if Dimension < 4 && Upper < 4
                indexerStyle = Style;
                indexer = mdemat.data.index.boxIndices(Dimension, Upper, style=indexerStyle);
                M = indexer;
                
                testCase.verifyEqual(size(M, 2), Dimension);
                testCase.verifyEqual(size(M, 1), Upper^Dimension);
                testCase.verifyTrue(all(M(:) >= 1 & M(:) <= Upper));
            end
        end
        
        function testResultConsistency(testCase)
            % TESTRESULTCONSISTENCY Test consistent results across calls.

            indexerStyle = 'F';
            
            indexer = mdemat.data.index.boxIndices(2, 3, style=indexerStyle);
            M1 = indexer;
            
            indexer = mdemat.data.index.boxIndices(2, 3, style=indexerStyle);
            M2 = indexer;
            
            testCase.verifyEqual(M1, M2);
        end
        
        function testStorageOrderDifference(testCase)
            % TESTSTORAGEORDERDIFFERENCE Test F vs C style ordering.

            indexerFStyle = 'F';
            indexerCStyle = 'C';
            
            indexerF = mdemat.data.index.boxIndices(2, 3, style=indexerFStyle);
            indexerC = mdemat.data.index.boxIndices(2, 3, style=indexerCStyle);
            
            MF = indexerF;
            MC = indexerC;
            
            testCase.verifyEqual(size(MF), size(MC));
            
            MF_sorted = sortrows(MF);
            MC_sorted = sortrows(MC);
            
            testCase.verifyEqual(MF_sorted, MC_sorted);
        end
        
        function testLowerUpperBounds(testCase)
            % TESTLOWERUPPERBOUNDS Test with both lower and upper bounds.

            indexerStyle = 'F';
            
            indexer = mdemat.data.index.boxIndices(2, 3, minIdx=2, style=indexerStyle);
            M = indexer;
            
            expected = [
                2, 2;
                3, 2;
                2, 3;
                3, 3
            ];
            
            M = sortrows(M);
            expected = sortrows(expected);
            
            testCase.verifyEqual(M, expected);
        end
        
        function testVectorLowerUpper(testCase)
            % TESTVECTORLOWERUPPER Test with vector lower and upper bounds.

            indexerStyle = 'F';
            
            lower = [1, 2];
            upper = [2, 3];
            indexer = mdemat.data.index.boxIndices(2, upper, minIdx = lower, style=indexerStyle);
            M = indexer;
            
            expected = [
                1, 2;
                2, 2;
                1, 3;
                2, 3
            ];
            
            M = sortrows(M);
            expected = sortrows(expected);
            
            testCase.verifyEqual(M, expected);
        end
        
        function testCacheAccess(testCase)
            % TESTCACHEACCESS Test cache property access.

            indexerStyle = 'F';
            
            indexer = mdemat.data.index.boxIndices(2, 3, style=indexerStyle);
            
            testCase.verifyEqual(size(indexer, 2), 2);
            testCase.verifyEqual(size(indexer, 1), 9);
            testCase.verifyEqual(size(indexer), [9, 2]);
        end
        
        function testRoundTripConversion(testCase)
            % TESTROUNDTRIPCONVERSION Test round-trip index conversion.

            indexerStyle = 'F';
            
            indexer = mdemat.data.index.boxIndices(2, 3, style=indexerStyle);
            
            original = indexer;
            [~, linear] = ismember(original, indexer, 'rows');
            reconstructed = indexer(linear, :);
            
            testCase.verifyEqual(reconstructed, original);
        end
    end
end