classdef TestStaticTimeNodes < matlab.unittest.TestCase
    % Static schedules are ordinary vectors, with no sentinel or timeline class.
    properties (TestParameter)
        Nodes = {[0, 0.1, 0.2, 0.5, 1], [-2, -1.5, 0, 0.3], [3, 3.2, 4, 6]}
    end
    methods (Test)
        function vectorScheduleHasExactlyItsFiniteIntervals(test, Nodes)
            time = mdemat.common.execution.timeData(Nodes(end), initial=Nodes(1));
            test.verifyEqual(time.Now, Nodes(1));
            for index = 1:numel(Nodes)-1
                time = mdemat.common.execution.prepareTime(time, Nodes(index+1)-time.Now);
                test.verifyEqual(time.Next, Nodes(index+1), 'AbsTol', 2e-15);
                time = mdemat.common.execution.commitTime(time);
                test.verifyEqual(time.Now, Nodes(index+1), 'AbsTol', 2e-15);
                test.verifyEqual(time.Count-1, index);
            end
            test.verifyEqual(time.Now, time.Final);
            test.verifyEqual(time.Count-1, numel(Nodes)-1);
            test.verifyTrue(isfinite(time.Next));
            reset = mdemat.common.execution.timeData(time.Final, initial=time.Initial);
            test.verifyEqual(reset.Now, Nodes(1));
            test.verifyEqual(reset.Count, 1);
        end

        function reversedIntervalsAndDuplicateNodesAreRejected(test)
            test.verifyError(@() mdemat.common.execution.timeData(1, initial=2), 'mdemat:ode:TimeInterval');
            time = mdemat.common.execution.timeData(1);
            test.verifyError(@() mdemat.common.execution.prepareTime(time, 0), ...
                'MATLAB:validators:mustBePositive');
            test.verifyError(@() mdemat.common.execution.prepareTime(time, -0.1), ...
                'MATLAB:validators:mustBePositive');
        end
    end
end
