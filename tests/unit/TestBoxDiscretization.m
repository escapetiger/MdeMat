classdef TestBoxDiscretization < matlab.unittest.TestCase
    methods (Test)
        function bothFamiliesCoverTheSameBox(test)
            for d=1:3
                bounds=repmat([-1,2],1,d); n=3*ones(1,d);
                structured=mdemat.common.geometry.boxMesh(bounds,n);
                simplex=mdemat.common.geometry.boxMesh(bounds,n,type="unstructured");
                test.verifyClass(structured,'mdemat.data.mesh.Grid');
                test.verifyClass(simplex,'mdemat.data.mesh.Triangulation');
                test.verifyEqual(simplex.BBox,bounds(:));
                test.verifyEqual(simplex.NElements,factorial(d)*prod(n));
                volumes=simplex.computeElementJacobianDeterminants()/factorial(d);
                test.verifyGreaterThan(min(volumes),0);
                test.verifyEqual(sum(volumes),3^d,'AbsTol',2e-12);
            end
        end

        function perturbationIsRepeatableWithoutGlobalRandomSideEffects(test)
            before=rng;
            a=mdemat.common.geometry.boxMesh([0,1,0,1],[4,3],type="unstructured",seed=19);
            test.verifyEqual(rng,before);
            b=mdemat.common.geometry.boxMesh([0,1,0,1],[4,3],type="unstructured",seed=19);
            c=mdemat.common.geometry.boxMesh([0,1,0,1],[4,3],type="unstructured",seed=20);
            test.verifyEqual(a.Vertices,b.Vertices);
            test.verifyNotEqual(a.Vertices,c.Vertices);
            test.verifyEqual(a.Elements,b.Elements);
        end

        function periodicBoundaryPairsSurviveActualRefinement(test)
            for d=1:3
                box=repmat([0,1],1,d);
                mesh=mdemat.common.geometry.boxMesh(box,2*ones(1,d), ...
                    type="unstructured",periodic=true);
                test.verifyEqual(full(sum(abs(mesh.FaceToFaceTable(mesh.Boundary,:)),2)), ...
                    ones(numel(mesh.Boundary),1));
                fine=mdemat.common.geometry.refineMesh(mesh,1);
                test.verifyEqual(full(sum(abs(fine.FaceToFaceTable(fine.Boundary,:)),2)), ...
                    ones(numel(fine.Boundary),1));
                test.verifyEqual(fine.Periodicity.Bounds,mesh.Periodicity.Bounds);
            end
        end

        function modalAndNodalPresetsBindTheirRealReferenceCell(test)
            for d=1:3
                config=struct('nDims',d,'xBBox',repmat([0,1],1,d), ...
                    'nx',2*ones(1,d),'xBasisOrder',2,'xBasisType','modal', ...
                    'xBasisPattern','Q','bc',[]);
                for kind=["structured","unstructured"]
                    for representation=["modal","nodal"]
                        config.xBasisType=representation;
                        space=mdemat.application.discretizeBox(config,meshType=kind);
                        coefficients=space.fit(@(x)1+sum(x,1));
                        [nodes,~]=mdemat.common.fem.referenceRule(space.Element.CellType,3);
                        actual=space.eval(nodes,coefficients);
                        expected=1+sum(spaceCoordinates(space,nodes),1);
                        test.verifyEqual(actual(:),expected(:),'AbsTol',3e-12);
                        test.verifyEqual(space.Conformity,"L2");
                    end
                end
            end
        end

        function invalidAndOversizedMeshesFailBeforeAllocation(test)
            test.verifyError(@()mdemat.common.geometry.boxMesh([0,1,0,1],2), ...
                'mdemat:geometry:boxMesh:Resolution');
            test.verifyError(@()mdemat.common.geometry.boxMesh([1,0],2), ...
                'mdemat:geometry:boxMesh:Bounds');
            test.verifyError(@()mdemat.common.geometry.boxMesh([0,1,0,1],[1e8,1e8], ...
                type="unstructured"),'mdemat:geometry:boxMesh:Capacity');
            test.verifyError(@()mdemat.common.geometry.boxMesh([0,1],4,type="unstructured",perturbation=0.2), ...
                'mdemat:geometry:boxMesh:Parameters');
            config=struct('nDims',1,'xBBox',[0,1],'nx',uint8(3), ...
                'xBasisOrder',uint8(0),'xBasisType','modal');
            test.verifyError(@()mdemat.application.discretizeBox(config), ...
                'mdemat:application:discretizeBox:Order');
            config.xBasisOrder='a';
            test.verifyError(@()mdemat.application.discretizeBox(config), ...
                'mdemat:application:discretizeBox:Order');
            config.xBasisOrder=uint8(2);
            test.verifyError(@()mdemat.application.discretizeBox(config,resolutionScale=.5), ...
                'MATLAB:validators:mustBeInteger');
        end
    end
end

function X=spaceCoordinates(space,xi)
X=zeros(space.NDims,size(xi,2),space.NMeshElements);
for cell=1:space.NMeshElements
    geometry=space.cellGeometry(cell);
    X(:,:,cell)=geometry.Origin+geometry.Jacobian*xi;
end
X=reshape(X,space.NDims,[]);
end
