classdef TestNumericalProcessesGuide < matlab.unittest.TestCase
    methods(Test)
        function conservativeCoordinatesRequireAnInvertibleMass(test)
            test.verifyError(@()mdemat.common.ode.conservedProblem(struct('Mass',0),1,0), ...
                'mdemat:ode:SingularConservedMass');
        end
        function guideHasIndependentEquationOracles(test)
            old=path;guard=onCleanup(@()path(old));
            addpath(fullfile(mdemat.utils.environment.toolboxRoot(),'doc'));
            r=NumericalProcesses();
            test.verifyEqual(r.Ordinary,diag(exp(-[1,2]*.2))*[1,2;3,4],AbsTol=7e-8);
            test.verifyEqual(r.Conserved,1/1.2,AbsTol=3e-15);
            test.verifyEqual(r.Constrained(2),r.Constrained(1)^2,AbsTol=2e-11);
            test.verifyEqual([3,1;1,2]*r.Static,[1;4],AbsTol=2e-15);
            test.verifyEqual(r.Interpolated,r.Queries.^4,AbsTol=2e-14);
            test.verifyEqual(r.OrdinaryReport.Status,'COMPLETED');
            test.verifyEqual(r.DaeReport.Status,'COMPLETED');
        end
    end
end
