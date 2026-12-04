classdef TestGlobalPointEvaluation < matlab.unittest.TestCase
    methods (Test)
        function nonuniformGridReturnsAllClosedCellIncidences(test)
            mesh=mdemat.data.mesh.Grid({[0,0.2,1],[-2,-0.3,2]});
            X=[0.1,0.2,0.8,-0.1;-1,-0.3,1,0];
            L=mdemat.common.geometry.locatePoints(mesh,X,batchSize=1);
            test.verifyEqual(L.PointIndices,[1,2,2,2,2,3]);
            test.verifyEqual(L.Cells,[1,1,2,3,4,4]);test.verifyEqual(L.Offsets,[1,2,6,7,7]);
            test.verifyEqual(L.Outside,[false,false,false,true]);
            for k=1:numel(L.Cells)
                test.verifyEqual(mesh.collocate(L.ReferenceCoordinates(:,k),L.Cells(k)),X(:,L.PointIndices(k)),AbsTol=6e-16);
            end
        end

        function provenTranslatedGridLookupUsesItsAffineMap(test)
            mesh=mdemat.data.mesh.Grid.uniform([1e5,1e5+2,-2e4,-2e4+3],[5,4]);
            xi=[0.13;-0.21];X=mesh.collocate(xi,7);
            L=mdemat.common.geometry.locatePoints(mesh,X);
            test.verifyEqual(L.Cells,7);test.verifyEqual(L.ReferenceCoordinates,xi,AbsTol=2e-10);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("quadrilateral",1));
            field=@(x)1+2*x(1,:,:)-3*x(2,:,:);c=mdemat.common.fem.interpolateField(space,field);
            values=mdemat.common.fem.evaluateAtPoints(space,c,X);
            test.verifyEqual(values,1+2*X(1,:)-3*X(2,:),AbsTol=2e-9);
        end

        function translatedGridEndpointsUseMapRoundoffWithoutSnapping(test)
            mesh=mdemat.data.mesh.Grid.uniform([1e12,1e12+1],3);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",0,conformity="L2"));
            h=mesh.AffineAxes.Spacing;X=[1e12,1e12+h,1e12+1];c=[2;5;7];
            [values,L]=mdemat.common.fem.evaluateAtPoints(space,c,X,trace="all");
            test.verifyEqual(values,[2,2,5,7],AbsTol=2e-14);
            test.verifyEqual(L.Cells,[1,1,2,3]);test.verifyEqual(L.PointIndices,[1,2,2,3]);
            known=mdemat.common.fem.evaluateField(space,c,X(2),elements=1,coordinateSystem="physical");
            test.verifyEqual(known,2,AbsTol=2e-14);
            test.verifyError(@()mdemat.common.fem.evaluateField(space,c,0.5+1e-6,elements=1),'mdemat:fem:OutsideCell');
            test.verifyError(@()mdemat.common.fem.evaluateAtPoints(space,c,1e12-0.01),'mdemat:fem:OutsideMesh');
        end

        function searchToleranceDoesNotAuthorizeFieldExtrapolation(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],3);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",0,conformity="L2"));
            L=mdemat.common.geometry.locatePoints(mesh,-1e-4,tolerance=1e-3);
            test.verifyEqual(L.Cells,1);
            test.verifyError(@()mdemat.common.fem.evaluateAtPoints(space,ones(3,1),-1e-4,tolerance=1e-3),'mdemat:fem:OutsideMesh');
            [v,L]=mdemat.common.fem.evaluateAtPoints(space,ones(3,1),-1e-4,tolerance=1e-3,outside="nan");
            test.verifyTrue(isnan(v));test.verifyEqual(L.Cells,0);
        end

        function anisotropicMapsDoNotTurnConditionNumberIntoPhysicalUncertainty(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1e-12],[1,1]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("quadrilateral",0,conformity="L2"));
            point=[0.5;-1e-15];
            test.verifyError(@()mdemat.common.fem.evaluateField(space,1,point,elements=1,coordinateSystem="physical"),'mdemat:fem:OutsideCell');
            test.verifyError(@()mdemat.common.fem.evaluateAtPoints(space,1,point,tolerance=2e-15),'mdemat:fem:OutsideMesh');
            L=mdemat.common.geometry.locatePoints(mesh,point);test.verifyTrue(L.Outside);
            inside=[0.5;0.2e-12];
            test.verifyEqual(mdemat.common.fem.evaluateAtPoints(space,1,inside),1,AbsTol=2e-14);
        end

        function discontinuousSharedFacetRequiresAnExplicitTrace(test)
            mesh=patchMesh();space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("triangle",0,conformity="L2"));
            c=[1;3];point=[0.5;0.5];
            test.verifyError(@()mdemat.common.fem.evaluateAtPoints(space,c,point),'mdemat:fem:AmbiguousTrace');
            [first,L]=mdemat.common.fem.evaluateAtPoints(space,c,point,trace="first");
            test.verifyEqual(first,1,AbsTol=2e-14);test.verifyEqual(L.Cells,1);
            [all,L]=mdemat.common.fem.evaluateAtPoints(space,c,point,trace="all");
            test.verifyEqual(all,[1,3],AbsTol=2e-14);test.verifyEqual(L.PointIndices,[1,1]);
            test.verifyEqual(L.Cells,[1,2]);test.verifyEqual(L.Offsets,[1,3]);
        end

        function coincidentCrackVerticesDoNotWeldIndependentCells(test)
            mesh=mdemat.data.mesh.Triangulation([0,0;1,0;0,1;1,0;1,1;0,1],[1,2,3;4,5,6]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("triangle",1));
            test.verifyEqual(space.NGlobalDofs,6);
            c=zeros(6,1);c(space.dofIndices(1))=1;c(space.dofIndices(2))=7;
            [values,L]=mdemat.common.fem.evaluateAtPoints(space,c,[0.5;0.5],trace="all");
            test.verifyEqual(values,[1,7],AbsTol=2e-14);test.verifyEqual(L.Cells,[1,2]);
        end

        function holesAndOutsidePointsProduceExplicitNanSamples(test)
            mesh=mdemat.data.mesh.Triangulation([0,0;1,0;0,1;3,0;4,0;3,1],[1,2,3;4,5,6]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("triangle",0,conformity="L2"));
            X=[0.2,2,3.2;0.2,0.4,0.2];c=[2;5];
            raw=mdemat.common.geometry.locatePoints(mesh,X);test.verifyEqual(raw.Outside,[false,true,false]);
            test.verifyEqual(raw.Cells,[1,2]);test.verifyEqual(raw.Offsets,[1,2,2,3]);
            test.verifyError(@()mdemat.common.fem.evaluateAtPoints(space,c,X),'mdemat:fem:OutsideMesh');
            [values,L]=mdemat.common.fem.evaluateAtPoints(space,c,X,trace="all",outside="nan");
            test.verifyEqual(values(:,[1,3]),[2,5],AbsTol=2e-14);test.verifyTrue(isnan(values(2)));
            test.verifyEqual(L.Cells,[1,0,2]);test.verifyEqual(L.PointIndices,[1,2,3]);test.verifyEqual(L.Offsets,1:4);
        end

        function tetrahedronBarycentricCoordinatesHaveAnIndependentOracle(test)
            vertices=[0,0,0;1.2,0.1,-0.1;0.2,1.3,0.2;-0.1,0.3,0.9];
            mesh=mdemat.data.mesh.Triangulation(vertices,[1,2,3,4]);
            xi=[0.1,0,0.4;0.2,0.3,0.4;0.3,0.2,0.4];J=(vertices(2:end,:)-vertices(1,:)).';X=vertices(1,:).'+J*xi;
            L=mdemat.common.geometry.locatePoints(mesh,X);
            test.verifyEqual(L.Cells,[1,1]);test.verifyEqual(L.ReferenceCoordinates,xi(:,1:2),AbsTol=3e-14);
            test.verifyEqual(L.Outside,[false,false,true]);
        end

        function centeredIntervalAndCompiledExpansionEvaluatePhysicalPoints(test)
            mesh=mdemat.data.mesh.Triangulation([2;2.7;4],[1,2;2,3]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",2));
            c=mdemat.common.fem.interpolateField(space,@(X)X(1,:,:).^2);X=[2.1,3.2];
            L=mdemat.common.geometry.locatePoints(mesh,X);
            test.verifyEqual(L.ReferenceCoordinates,[0.1/0.7,0.5/1.3],AbsTol=3e-15);
            test.verifyEqual(mdemat.common.fem.evaluateAtPoints(space,c,X),X.^2,AbsTol=3e-13);
            dg=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[2,2.7,4]}),mdemat.common.fem.orthotopeExpansion(1,2));
            c=dg.fit(@(x)1+2*x+3*x.^2);
            test.verifyEqual(mdemat.common.fem.evaluateAtPoints(dg,c,X),1+2*X+3*X.^2,AbsTol=4e-13);
            % A compiled simplex interval retains its own [0,1] reference.
            basis=mdemat.data.function.Linear([0;1],offset=[1;0]);
            element=mdemat.common.fem.Element(mdemat.data.geometry.Simplex([0,1]),basis,representation='linear');
            old=mdemat.common.fem.Space(mesh,element);coeff=zeros(old.NGlobalDofs,1);
            for e=1:mesh.NElements
                v=mesh.Vertices(mesh.Elements(e,:));coeff(old.dofIndices(e))=[v(1);v(2)-v(1)];
            end
            test.verifyEqual(mdemat.common.fem.evaluateAtPoints(old,coeff,3.8),3.8,AbsTol=2e-14);
        end

        function vectorFieldsKeepTheirComponentAndFieldAxes(test)
            space=mdemat.common.fem.Space(patchMesh(),mdemat.common.fem.brezziDouglasMariniElement("triangle",1));
            c=mdemat.common.fem.interpolateField(space,@vectorFields);X=[0.1,0.8;0.2,0.8];
            [values,L]=mdemat.common.fem.evaluateAtPoints(space,c,X,batchSize=1);
            test.verifySize(values,[2,2,2]);test.verifyEqual(values(:,:,1),[1+X(1,:);2-X(2,:)],AbsTol=3e-13);
            test.verifyEqual(values(:,:,2),[3*X(1,:);-X(2,:)],AbsTol=3e-13);
            for p=1:size(X,2)
                expected=mdemat.common.fem.evaluateField(space,c,X(:,p),elements=L.Cells(p),coordinateSystem="physical");
                test.verifyEqual(reshape(values(:,p,:),2,1,1,2),expected,AbsTol=3e-14);
            end
            [empty,L]=mdemat.common.fem.evaluateAtPoints(space,c,zeros(2,0),trace="all");
            test.verifyEqual(size(empty,1),2);test.verifyEqual(size(empty,2),0);test.verifyEqual(size(empty,3),2);test.verifyEqual(L.Offsets,1);
        end

        function explicitBudgetPreventsUnboundedPointIncidenceStorage(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],2);
            test.verifyError(@()mdemat.common.geometry.locatePoints(mesh,zeros(1,1000),maxBytes=128),'mdemat:geometry:PointLocationBudget');
        end
    end
end
function mesh=patchMesh()
mesh=mdemat.data.mesh.Triangulation([0,0;1,0;0,1;1,1],[1,2,3;2,4,3]);
end
function values=vectorFields(X)
values=cat(4,cat(1,1+X(1,:,:),2-X(2,:,:)),cat(1,3*X(1,:,:),-X(2,:,:)));
end
