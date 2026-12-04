classdef TestSpatialCacheIdentity < matlab.unittest.TestCase
    methods (TestClassSetup)
        function helpers(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')),'fixtures','methods')));
        end
    end
    methods (Test)
        function primalVariantReassemblesOnlyForMathematicalChanges(test)
            space=scalarSpace();method=SpatialPrimalProbe(space);
            first=method.solve(2);again=method.solve(2);
            test.verifyEqual(again.U,first.U,AbsTol=1e-13);
            test.verifyEqual(method.AssemblyCount,1);
            method.Scale=2;actual=method.solve(2);
            fresh=SpatialPrimalProbe(space);fresh.Scale=2;expected=fresh.solve(2);
            test.verifyEqual(actual.U,expected.U,AbsTol=1e-13);
            test.verifyEqual(actual.U,first.U/2,AbsTol=1e-13);
            test.verifyEqual(method.AssemblyCount,2);
        end
        function activePrimalChangeCannotPublishOrKeepOldMatrix(test)
            method=SpatialPrimalProbe(scalarSpace());method.solve(2);
            method.ChangeOnLoad=true;
            test.verifyError(@()method.solve(2),'mdemat:application:SpatialParametersChanged');
            test.verifyEqual(method.Status,"FAILED");test.verifyEmpty(fieldnames(method.Solution));
            actual=method.solve(2);fresh=SpatialPrimalProbe(method.Space);fresh.Scale=2;expected=fresh.solve(2);
            test.verifyEqual(actual.U,expected.U,AbsTol=1e-13);
            test.verifyEqual(method.AssemblyCount,2);
        end
        function heatVariantRebindsOperatorsAndReduction(test)
            space=scalarSpace();method=SpatialHeatProbe(space);initial=[0;1;1;0];
            method.prepare();first=method.solve(initial,.1,dt=.1);
            test.verifyEqual(method.AssemblyCount,1);
            method.Scale=2;[actual,report]=method.solve(initial,.1,dt=.1);
            fresh=SpatialHeatProbe(space);fresh.Scale=2;expected=fresh.solve(initial,.1,dt=.1);
            test.verifyEqual(actual.U,expected.U,AbsTol=2e-13);
            test.verifyGreaterThan(norm(first.U-actual.U),1e-3);
            test.verifyFalse(report.ReusedSpatialOperators);test.verifyEqual(method.AssemblyCount,2);
            [~,report]=method.solve(initial,.1,dt=.1);
            test.verifyTrue(report.ReusedSpatialOperators);test.verifyEqual(method.AssemblyCount,2);
        end
        function heatAssemblyChangeDoesNotCommitCandidatePair(test)
            method=SpatialHeatProbe(scalarSpace());method.ChangeOnAssembly=true;
            test.verifyError(@()method.prepare(),'mdemat:application:SpatialParametersChanged');
            test.verifyEmpty(method.Mass);test.verifyEmpty(method.Stiffness);
            test.verifyEqual(method.Status,"FAILED");
            method.prepare();fresh=SpatialHeatProbe(method.Space);fresh.Scale=2;fresh.prepare();
            test.verifyEqual(method.Mass,fresh.Mass,AbsTol=2e-13);
            test.verifyEqual(method.Stiffness,fresh.Stiffness,AbsTol=2e-13);
        end
    end
end
function space=scalarSpace()
space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],3),mdemat.common.fem.lagrangeElement('interval',1));
end
