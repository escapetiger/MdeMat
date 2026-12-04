classdef TestOdeHeatMeshes < matlab.unittest.TestCase
    methods (TestClassSetup)
        function pathToExamples(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox/examples/parabolic')));
        end
    end
    methods (Test)
        function selectedSpatialMethodControlsTheActualSemidiscreteReference(test)
            for kind=["structured","unstructured"]
                before=rng;
                result=heatEquationExample(meshType=kind,meshSeed=7, ...
                    interiorPoints=12,finalTime=.0043,implicitStep=.002,explicitStep=.0005,imexStep=.002);
                test.verifyEqual(rng,before);
                test.verifyEqual(result.MeshType,kind);
                raw=result.Details;L=raw.SpatialMatrix;
                [~,reference]=ode45(@(~,u)L*u,[0,raw.finalTime],sin(pi*raw.x), ...
                    odeset('RelTol',1e-12,'AbsTol',1e-14));
                test.verifyEqual(raw.semiDiscreteExact,reference(end,:).',AbsTol=3e-12);
                expected=sqrt(abs(raw.solutions-raw.semiDiscreteExact.').^2*raw.Weights);
                test.verifyEqual(result.Tables.WorkPrecision.SemidiscreteL2Error,expected,AbsTol=1e-14);
                if kind=="unstructured"
                    test.verifyClass(raw.Mesh,'mdemat.data.mesh.Triangulation');
                    test.verifyGreaterThan(std(diff([0;raw.x;1])),1e-5);
                else
                    test.verifyClass(raw.Mesh,'mdemat.data.mesh.Grid');
                end
            end
        end
    end
end
