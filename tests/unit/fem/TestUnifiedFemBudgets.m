classdef TestUnifiedFemBudgets < matlab.unittest.TestCase
    % Public allocation boundaries fail before constructing huge local data.
    methods (Test)
        function oversizedPolynomialConstructionFailsBeforeAllocating(test)
            test.verifyError(@()mdemat.common.fem.elementRecipe("hexahedron","Lagrange",200,"H1"), ...
                'mdemat:fem:ConstructionBudget');
            test.verifyError(@()mdemat.common.fem.lagrangeElement("hexahedron",200), ...
                'mdemat:fem:Degree');
            test.verifyError(@()mdemat.common.fem.polynomialExponents(40,3,"Q"), ...
                'mdemat:fem:PolynomialBudget');
        end
        function oversizedQuadratureFailsBeforeTensorOrEigenAllocation(test)
            test.verifyError(@()mdemat.common.fem.referenceRule("hexahedron",20000), ...
                'mdemat:fem:QuadratureBudget');
            [x,w]=mdemat.common.fem.referenceRule("tetrahedron",8);
            test.verifyEqual(sum(w),1/6,AbsTol=2e-15);
            test.verifyTrue(all(x>=0,'all')&&all(sum(x,1)<=1));
        end
        function simplexResolutionUsesAltitudeRatherThanEdgeLength(test)
            height=1e-5;
            mesh=mdemat.data.mesh.Triangulation([0,0;1,0;.5,height],[1,2,3]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("triangle",0));
            scale=mdemat.custom.dg.timeStepScale(space,0,"uwdg",[0;1]);
            test.verifyGreaterThan(mesh.computeMeasure(),.49);
            test.verifyEqual(scale.LengthScale,height,RelTol=1e-13);
            test.verifyEqual(scale.Rate,1/height,RelTol=1e-13);
            test.verifyFalse(scale.StabilityCertified);
        end
        function conformingMultiplierSolvesTheGlobalConsistentMass(test)
            mesh=mdemat.data.mesh.Grid({[0,.3,1]});
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1));
            left=.3/6*[2,1;1,2];right=.7/6*[2,1;1,2];
            mass=zeros(3);mass(1:2,1:2)=left;mass(2:3,2:3)=mass(2:3,2:3)+right;
            weighted=zeros(3);weighted(1:2,1:2)=left;
            weighted(2:3,2:3)=weighted(2:3,2:3)+3*right;
            matrix=mdemat.common.fem.multiplicationMatrix(space,[1;3]);
            test.verifyEqual(full(mass*matrix),weighted,AbsTol=3e-14);
            test.verifyGreaterThan(nnz(matrix(1,2:3)),0);
            test.verifyError(@()mdemat.common.fem.multiplicationMatrix(space,[1;3],maxBytes=1), ...
                'mdemat:fem:MultiplicationBudget');
        end
    end
end
