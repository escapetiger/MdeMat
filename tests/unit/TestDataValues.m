classdef TestDataValues < matlab.unittest.TestCase
    methods (Test)
        function signedQuadraturePreservesTheFunctional(test)
            q = mdemat.data.sample.quadratureData([0, 0, 2], [-1; 0; 3]);
            test.verifyEqual(q.Nodes, [0, 0, 2]);
            test.verifyEqual(q.Weights, [-1, 0, 3]);
            test.verifyEqual(q.Weights * q.Nodes.'.^2, 12);
            q = mdemat.data.sample.quadratureData(zeros(2, 0), zeros(0, 1));
            test.verifySize(q.Nodes, [2, 0]);
            test.verifySize(q.Weights, [1, 0]);
            test.verifyError(@() mdemat.data.sample.quadratureData([1, 2], 1), ...
                'mdemat:sample:QuadratureShape');
        end

        function pointIdentityIsIndependentOfCoordinates(test)
            q = mdemat.data.sample.fieldSamples([1, 2], 7, ...
                coordinates=[0, 0], elementIds=[1, 2], traceIds=[2, 1], connectivity=[1, 2]);
            test.verifyEqual(q.Values, [1, 2]);
            test.verifyEqual(q.Coordinates, [0, 0]);
            test.verifyEqual(q.ElementIds, [1, 2]);
            test.verifyEqual(q.TraceIds, [2, 1]);
            test.verifyEqual(q.Connectivity, [1, 2]);
        end

        function compactTensorAxesDoNotReorderValues(test)
            values = sparse([1, 2, nan, 4, 5, 6; 2i, 0, 3, 4, 5, 6]);
            q = mdemat.data.sample.fieldSamples(values, [4, 2], axes={[2, 0], [1, 3, 5]});
            test.verifyEqual(q.Values, values);
            test.verifyEqual(q.ComponentIds, [4, 2]);
            test.verifyEqual(q.Axes, {[2, 0], [1, 3, 5]});
            test.verifyFalse(isfield(q, 'Coordinates'));
            test.verifyError(@() mdemat.data.sample.fieldSamples(ones(1, 2), 1), ...
                'mdemat:sample:Coordinates');
            test.verifyError(@() mdemat.data.sample.fieldSamples(ones(1, 2), 1, ...
                coordinates=[0, 1], axes={[0, 1]}), 'mdemat:sample:Coordinates');
            test.verifyError(@() mdemat.data.sample.fieldSamples(ones(1, 2), 1, ...
                coordinates=[0, 1], connectivity=[1, 3]), 'mdemat:sample:Connectivity');
            empty = mdemat.data.sample.fieldSamples(zeros(1, 0), 1, coordinates=zeros(2, 0));
            test.verifySize(empty.Coordinates, [2, 0]);
        end

        function coefficientLayoutKeepsExplicitOrderAndZeroBlocks(test)
            q = mdemat.data.index.blockLayout(["b", "a", "lambda"], {[2, 3], [2, 0], 1});
            test.verifyEqual(q.Names, ["b", "a", "lambda"]);
            test.verifyEqual(q.Shapes, {[2, 3], [2, 0], [1, 1]});
            test.verifyEqual(fieldnames(q), {'Names'; 'Shapes'});
            q = mdemat.data.index.blockLayout(strings(1, 0), {});
            test.verifyEmpty(q.Names);
            test.verifyError(@() mdemat.data.index.blockLayout(["a", "a"], {[2, 1], [1, 1]}), ...
                'mdemat:index:BlockLayout');
            test.verifyError(@() mdemat.data.index.blockLayout("a", {[flintmax, 2]}), ...
                'mdemat:index:Capacity');
        end

        function cooAccumulatesBeforeAnyOwnerPruning(test)
            table = [ones(20, 2), repmat(1e-15, 20, 1)];
            actual = mdemat.common.linalg.sparseFromTriplets(table, 1, 1);
            test.verifyEqual(actual, sparse(table(:, 1), table(:, 2), table(:, 3), 1, 1));
            test.verifyGreaterThan(full(actual), 1e-14);
            table = [1, 1, 1i; 1, 1, 2; 2, 1, 1e-15];
            test.verifyEqual(mdemat.common.linalg.sparseFromTriplets(table, 2, 1), ...
                sparse([1; 1; 2], [1; 1; 1], [1i; 2; 1e-15], 2, 1));
            test.verifyError(@() mdemat.common.linalg.sparseFromTriplets([0, 1, 1], 2, 2), ...
                'mdemat:linalg:TripletIndices');
            test.verifySize(mdemat.common.linalg.sparseFromTriplets(zeros(0, 3), 0, 4), [0, 4]);
            test.verifyError(@() mdemat.common.linalg.sparseFromTriplets( ...
                zeros(0, 3), uint64(flintmax)+1, 0), 'mdemat:linalg:TripletShape');
        end

        function cancellationDoesNotEraseRepresentedFactors(test)
            f = mdemat.data.lowrank.MatrixFactors([1, 1+1e-8], diag([1, -1]), [1, 1]);
            test.verifyEqual(mdemat.common.lowrank.weightedNorm(f), abs(f.materialize()), 'RelTol', 1e-7);
            test.verifyGreaterThan(mdemat.common.lowrank.weightedNorm(f), 0);
            test.verifyEqual(f.Axes, ["row", "column"]);
        end

        function complexWeightedFactorsMatchDenseNorm(test)
            u = [1, 2i; 3-1i, -2; 0.5, 1i];
            v = [1i, 2; 3, 1-i]; s = [2, 1i; 1, -1];
            cx = [2, 1i, 0; 0, 1, -0.5; 0, 0, 3];
            cv = [2, 1i; 0, 1];
            f = mdemat.data.lowrank.MatrixFactors(u, s, v, LeftMetric=cx'*cx, RightMetric=cv'*cv);
            test.verifyEqual(mdemat.common.lowrank.weightedNorm(f), norm(cx*f.materialize()*cv', 'fro'), 'RelTol', 2e-14);
            f = mdemat.data.lowrank.MatrixFactors(zeros(3, 0), zeros(0), zeros(2, 0));
            test.verifyEqual(mdemat.common.lowrank.weightedNorm(f), 0);
            test.verifyError(@() mdemat.data.lowrank.MatrixFactors(1, 1, 1, Axes=["x", "x"]), ...
                'mdemat:tensor:Axes');
        end
    end
end
