classdef TestGradedBoxMesh < matlab.unittest.TestCase
    methods (Test)
        function unitGradingKeepsTheProvenAffineMap(test)
            original=mdemat.common.geometry.boxMesh([-2,3,1,4],[4,3]);
            graded=mdemat.common.geometry.boxMesh([-2,3,1,4],[4,3],grading=[1,1]);
            test.verifyTrue(graded.IsUniform);
            test.verifyEqual(graded.AffineAxes,original.AffineAxes);
            test.verifyEqual(graded.Vertices,original.Vertices);
        end

        function anisotropicGradingAndNestedRefinementRetainTheDomain(test)
            mesh=mdemat.common.geometry.boxMesh([-2,2,1,10],[4,3],grading=[2,1]);
            test.verifyFalse(mesh.IsUniform);
            test.verifyEqual(mesh.Vertices{1},[-2,-1.75,-1,0.25,2]);
            test.verifyEqual(mesh.Vertices{2},[1,4,7,10]);
            fine=mdemat.common.geometry.refineMesh(mesh,2);
            for axis=1:2
                test.verifyEqual(fine.Vertices{axis}(1:4:end),mesh.Vertices{axis});
            end
            test.verifyEqual(sum(mesh.computeElementJacobianDeterminants()),36,AbsTol=2e-13);
            test.verifyEqual(sum(fine.computeElementJacobianDeterminants()),36,AbsTol=2e-13);
        end

        function unsupportedOrUnresolvableGradingFailsExplicitly(test)
            test.verifyError(@()mdemat.common.geometry.boxMesh([0,1],4,grading=[1,2]), ...
                'mdemat:geometry:boxMesh:Grading');
            test.verifyError(@()mdemat.common.geometry.boxMesh([0,1],4,grading=[]), ...
                'mdemat:geometry:boxMesh:Grading');
            test.verifyError(@()mdemat.common.geometry.boxMesh([0,1],4, ...
                type="unstructured",grading=2),'mdemat:geometry:boxMesh:GradingMeshType');
            test.verifyError(@()mdemat.common.geometry.boxMesh([1,2],4,grading=100), ...
                'mdemat:geometry:boxMesh:GradingResolution');
            test.verifyError(@()mdemat.common.geometry.boxMesh([0,1],100,grading=2,maxBytes=1024), ...
                'mdemat:geometry:boxMesh:Capacity');
        end
    end
end
