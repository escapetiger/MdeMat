classdef TestIndexContracts < matlab.unittest.TestCase
    methods (Test)
        function orderedSumLevelsAndLookupsRemainExact(test)
            expectedF = [1,1;2,1;1,2;3,1;2,2;1,3];
            expectedC = [1,1;1,2;2,1;1,3;2,2;3,1];
            test.verifyEqual(mdemat.data.index.sumBoundedIndices(2, 4), expectedF);
            test.verifyEqual(mdemat.data.index.sumBoundedIndices(2, 4, style='C'), expectedC);
            [found, position] = ismember([2,1;8,8;2,1], expectedF, 'rows');
            test.verifyEqual(found, [true;false;true]);
            test.verifyEqual(position, [2;0;2]);
            test.verifyEqual(expectedF([3,1,3], :), [1,2;1,1;1,2]);
        end
        function rectangularBoundsKeepStylesAndRejectCapacity(test)
            test.verifyEqual(mdemat.data.index.boxIndices(2, [3, 4], minIdx=[2, 3]), ...
                [2,3;3,3;2,4;3,4]);
            test.verifyEqual(mdemat.data.index.boxIndices(2, [3, 4], minIdx=[2, 3], style='C'), ...
                [2,3;2,4;3,3;3,4]);
            test.verifyError(@() mdemat.data.index.boxIndices(2, [2, 3, 4]), ...
                'mdemat:data:index:boxIndices:InvalidInput');
            test.verifyError(@() mdemat.data.index.boxIndices(3, 1e9), ...
                'mdemat:data:index:MultiIndexer:CapacityExceeded');
            test.verifyError(@() mdemat.data.index.sumBoundedIndices(10, 100), ...
                'mdemat:data:index:sumBoundedIndices:CapacityExceeded');
        end
        function originalIntegerStorageCannotRoundPastCapacity(test)
            beyond = uint64(flintmax)+uint64(1);
            test.verifyError(@() mdemat.data.index.MultiIndexer(shape=beyond), ...
                'mdemat:data:index:MultiIndexer:CapacityExceeded');
            map = mdemat.data.index.MultiIndexer(shape=3);
            test.verifyError(@() map.factorToMulti({beyond}), ...
                'mdemat:data:index:MultiIndexer:InvalidInput');
            test.verifyError(@() map.factorToMulti({1e100}), ...
                'mdemat:data:index:MultiIndexer:InvalidInput');
            test.verifyError(@() map.multiToLinear(beyond), ...
                'mdemat:data:index:MultiIndexer:InvalidInput');
            test.verifyEqual(map.multiToLinear([-flintmax; flintmax], pad='wrap'), [1; 2]);
            large = mdemat.data.index.MultiIndexer(shape=flintmax);
            test.verifyEqual(large.linearToMulti(flintmax), flintmax);
            test.verifyEqual(large.multiToLinear(flintmax), flintmax);
        end

        function singletonReflectionAndEmptyFactorsAreDefined(test)
            map = mdemat.data.index.MultiIndexer(shape=[1, 3]);
            test.verifyEqual(map.multiToLinear([-9,1;0,2;8,3], pad='reflect'), [1;2;3]);
            test.verifySize(map.factorToMulti({[], 1:3}), [0, 2]);
            test.verifySize(map.linearToMulti([]), [0, 2]);
            test.verifySize(map.multiToLinear(zeros(0, 2)), [0, 1]);
            test.verifyFalse(isa(map, 'handle'));
            test.verifyFalse(ismethod(map, 'setShape'));
            test.verifyError(@() map.generate(maxBytes=1), ...
                'mdemat:data:index:MultiIndexer:CapacityExceeded');
        end
    end
end
