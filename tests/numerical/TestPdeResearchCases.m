classdef TestPdeResearchCases < matlab.unittest.TestCase
    % Manufactured PDEs exercise actual application factories and boundaries.
    methods (TestClassSetup)
        function examplePackage(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples')));
        end
    end
    methods (Test)
        function twoDimensionalEllipticBoundariesUseTheSamePhysicalField(test)
            item=caseItem();item.Dimension=2;
            for meshType=["structured","unstructured"]
                item.MeshType=meshType;
                for method=["h1","ldg"]
                    item.Method=method;
                    for boundary=["dirichlet","neumann","robin","mixed"]
                        item.Boundary=boundary;
                        [record,report]=mdematstudy.ellipticCase(item,1);
                        test.verifyTrue(report.Converged);
                        test.verifyLessThan(record.L2,.02);
                        test.verifyEqual(sum(record.Weights),1,AbsTol=2e-13);
                        test.verifyEqual(record.H,.25);test.verifyEqual(record.Dt,0);
                        test.verifyEqual(record.Time,0);
                        test.verifyFalse(any(ismember(fieldnames(record),{'Mesh','Space','Solver','Solution'})));
                    end
                end
            end
        end
        function twoDimensionalDiffusionBoundariesRetainAcceptedTimeAndErrors(test)
            item=caseItem();item.Problem="diffusion";item.Dimension=2;
            for meshType=["structured","unstructured"]
                item.MeshType=meshType;
                for method=["h1","ldg"]
                    item.Method=method;
                    for boundary=["dirichlet","neumann","robin","mixed"]
                        item.Boundary=boundary;
                        [record,report]=mdematstudy.diffusionCase(item,1);
                        test.verifyTrue(report.Converged);
                        test.verifyLessThan(record.L2,.02);
                        test.verifyEqual(record.Time,item.FinalTime);
                        test.verifyEqual(record.Dt,item.Dt);
                        test.verifyTrue(all(isfinite(record.Values),'all'));
                        test.verifyGreaterThan(min(record.Weights),0);
                    end
                end
            end
        end
        function timeHalvingsConvergeAgainstTheSameSpatialProblem(test)
            item=caseItem();item.Problem="diffusion";item.Boundary="periodic";
            item.FinalTime=.08;
            for timeMethod=["be","sdirk3"]
                item.TimeMethod=timeMethod;item.Dt=.02;
                coarse=mdematstudy.diffusionCase(item,1);
                item.Dt=.01;fine=mdematstudy.diffusionCase(item,2);
                item.Dt=.00125;reference=mdematstudy.diffusionCase(item,3);
                test.verifyEqual(coarse.Coordinates,reference.Coordinates);
                test.verifyEqual(fine.Coordinates,reference.Coordinates);
                coarseError=mdemat.utils.analyze.weightedError(coarse.Values,reference.Values,reference.Weights);
                fineError=mdemat.utils.analyze.weightedError(fine.Values,reference.Values,reference.Weights);
                ratio=coarseError.L2/fineError.L2;
                threshold=1.5;if timeMethod=="sdirk3",threshold=5;end
                test.verifyGreaterThan(ratio,threshold);
                test.verifyGreaterThan(fineError.L2,0);
            end
        end
    end
end
function item=caseItem()
item=struct('Problem',"elliptic",'Mode',"boundary",'MeshType',"structured", ...
    'Dimension',1,'Resolution',4,'Degree',2,'Method',"h1",'Boundary',"mixed", ...
    'FinalTime',.04,'Dt',.01,'TimeMethod',"be");
end
