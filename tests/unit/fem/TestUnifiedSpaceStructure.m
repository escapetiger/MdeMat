classdef TestUnifiedSpaceStructure < matlab.unittest.TestCase
    methods (Test)
        function intervalVertexAndCellEntityIdsHaveDirectOracle(test)
            reference=mdemat.data.mesh.referenceCell("interval");
            test.verifyEqual(reference.Vertices,[-.5,.5]);
            test.verifyEqual(reference.Entities{1},{1,2});
            test.verifyEqual(reference.Entities{2},{[1,2]});
            mesh=mdemat.data.mesh.Grid({[-3,-1,.25,4]});
            scalar=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("interval",0));
            topology=mesh.topology();
            for cell=1:3
                g=scalar.cellGeometry(cell);
                test.verifyEqual([g.Entities{1}{1}.EntityId,g.Entities{1}{2}.EntityId],[cell,cell+1]);
                test.verifyEqual(g.Entities{2}{1}.EntityId,cell);
                test.verifyEqual(g.Entities{1}{1}.VertexIds,cell);
                test.verifyEqual(g.Entities{1}{2}.VertexIds,cell+1);
                test.verifyEqual(g.Entities{2}{1}.VertexIds,[cell,cell+1]);
                test.verifyEqual(topology.CellEntities{1}(cell,:),[cell,cell+1]);
                test.verifyEqual(topology.CellEntities{2}(cell),cell);
                test.verifyEqual(g.Entities{1}{1}.OutwardNormal,-1);
                test.verifyEqual(g.Entities{1}{2}.OutwardNormal,1);
            end
            for p=1:4
                space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",p));
                expected=[0,p,1:p-1].'+1+(0:2)*p;
                test.verifyEqual(space.dofIndices(),expected);
            end
        end

        function largeTensorNodalGridKeepsIncidenceImplicit(test)
            resolution=[1000,1200,40];mesh=mdemat.data.mesh.Grid.uniform([0,2,-1,3,4,5],resolution);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("hexahedron",2));
            test.verifyEqual(space.DofMap.Kind,"tensorNodal");test.verifyEmpty(space.DofMap.CellDofs);
            test.verifyEqual(space.NGlobalDofs,prod(2*resolution+1));
            map=space.DofMap;bytes=whos('map');test.verifyLessThan(bytes.bytes,32768);
            selected=[mesh.NElements,1,1201];ids=space.dofIndices(selected);
            test.verifySize(ids,[27,3]);test.verifyEqual(max(ids(:,1)),space.NGlobalDofs);test.verifyEqual(min(ids(:,2)),1);
            geometry=space.cellGeometry(mesh.NElements);
            test.verifyEqual(geometry.Jacobian,diag([2,4,1]./resolution));
            test.verifyEqual(geometry.Entities{4}{1}.EntityId,mesh.NElements);
            test.verifyError(@()space.Topology,'mdemat:mesh:TopologyExpansionBudget');
            test.verifyError(@()space.dofIndices(),'mdemat:fem:DofExpansionBudget');
            shape=2*resolution+1;rank=[1000,1200,40];interior=1+rank*[1,cumprod(shape(1:2))].';
            incidence=mdemat.common.fem.incidentDofs(space,[1,space.NGlobalDofs,interior,interior]);
            test.verifyEqual(diff(incidence.Offsets),[1;1;8;8]);
            for request=1:4
                rows=incidence.Offsets(request):incidence.Offsets(request+1)-1;
                cellIds=incidence.Cells(rows);local=incidence.LocalDofs(rows);actual=space.dofIndices(cellIds);
                test.verifyEqual(actual(sub2ind(size(actual),local,(1:numel(rows)).')),incidence.GlobalIds(rows));
            end
            empty=mdemat.common.fem.incidentDofs(space,[]);test.verifyEqual(empty.Offsets,1);test.verifyEmpty(empty.Cells);
        end

        function tensorNodeRanksMatchIndependentLobattoCoordinates(test)
            types=["interval","quadrilateral","hexahedron"];
            allAxes={[-1,-.4,.7],[.2,.5,1.4,2],[-.3,.1,1]};
            for d=1:3
                mesh=mdemat.data.mesh.Grid(allAxes(1:d));resolution=cellfun(@(x)numel(x)-1,allAxes(1:d));
                for p=1:4
                    space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement(types(d),p));
                    test.verifyEqual(space.NGlobalDofs,prod(p*resolution+1));
                    ids=space.dofIndices();test.verifyEqual(unique(ids(:)),(1:space.NGlobalDofs).');
                    axisNodes=cell(1,d);z=lobatto(p);
                    for axis=1:d
                        coarse=allAxes{axis};nodes=[];
                        for cellId=1:resolution(axis),nodes=[nodes,coarse(cellId)+(coarse(cellId+1)-coarse(cellId))*(z(1:end-1)+.5)];end %#ok<AGROW>
                        axisNodes{axis}=[nodes,coarse(end)];
                    end
                    fine=p*resolution+1;stride=[1,cumprod(fine(1:end-1))];r=space.Element.Recipe;
                    for cellId=1:space.NMeshElements
                        g=space.cellGeometry(cellId);
                        for row=1:space.NLocalDofs
                            q=r.Dofs(row);entity=g.Entities{q.EntityDimension+1}{q.EntityIndex};eta=q.EntityCoordinates;
                            if isempty(eta),eta=zeros(q.EntityDimension,1);end
                            [~,X]=mdemat.common.fem.entityEmbedding(entity,eta);
                            globalId=ids(row,cellId);multi=1+mod(floor((globalId-1)./stride),fine);
                            expected=zeros(d,1);for axis=1:d,expected(axis)=axisNodes{axis}(multi(axis));end
                            test.verifyEqual(X,expected,AbsTol=3e-14);
                        end
                    end
                    if resolution(1)>1
                        shared=intersect(ids(:,1),ids(:,2));test.verifyNumElements(shared,(p+1)^(d-1));
                    end
                    restored=mdemat.common.fem.restoreSpace(mdemat.custom.execution.State.describeRepresentation(space));
                    test.verifyEqual(restored.DofMap,space.DofMap);
                end
            end
        end

        function selectedGridGeometryMatchesCanonicalVertexIncidence(test)
            types=["interval","quadrilateral","hexahedron"];axes={[-.7,.2,1],[.1,.4,1.3],[-1,-.2,.6]};
            for d=1:3
                mesh=mdemat.data.mesh.Grid(axes(1:d));space=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement(types(d),0));
                topology=mesh.topology();reference=space.Element.Recipe.ReferenceVertices;
                for cell=space.NMeshElements:-1:1
                    g=space.cellGeometry(cell);cellVertices=topology.Cells(cell,:);
                    for dimension=0:d
                        for entity=1:numel(g.Entities{dimension+1})
                            actual=g.Entities{dimension+1}{entity};id=topology.CellEntities{dimension+1}(cell,entity);
                            expected=topology.Entities{dimension+1}(id);[~,local]=ismember(expected.VertexIds,cellVertices);
                            test.verifyEqual(actual.EntityId,id);test.verifyEqual(actual.VertexIds,expected.VertexIds);
                            test.verifyEqual(actual.ReferenceVertices,reference(:,local));test.verifyEqual(actual.Type,expected.Type);
                            test.verifyEqual(actual.Vertices,expected.Vertices,AbsTol=2e-14);
                            test.verifyEqual(actual.TangentFrame,expected.TangentFrame,AbsTol=2e-14);
                            test.verifyEqual(actual.Normal,expected.Normal,AbsTol=2e-14);
                            test.verifyEqual(actual.Measure,expected.Measure,RelTol=2e-14,AbsTol=2e-14);
                        end
                    end
                end
            end
        end

        function tensorEntitiesCoverEveryFreeAndFixedAxisCombination(test)
            % An entity is defined by free coordinates and fixed signs.
            % Use SETDIFF in this independent geometric oracle, while the
            % construction uses tiny direct-index complements.
            types=["interval","quadrilateral","hexahedron"];
            for d=1:3
                reference=mdemat.data.mesh.referenceCell(types(d));
                for dimension=0:d
                    entities=reference.Entities{dimension+1};signatures=zeros(1,numel(entities));
                    patterns=zeros(1,numel(entities));
                    for entity=1:numel(entities)
                        ids=entities{entity};vertices=reference.Vertices(:,ids);
                        free=find(max(vertices,[],2)>min(vertices,[],2)).';
                        fixed=setdiff(1:d,free);
                        selected=all(reference.Vertices(fixed,:)==vertices(fixed,1),1);
                        test.verifyNumElements(free,dimension);
                        test.verifyEqual(sort(ids),find(selected));
                        test.verifyEqual(numel(ids),2^dimension);
                        signatures(entity)=sum(2.^(ids-1));
                        patterns(entity)=sum(2.^(free-1));
                    end
                    test.verifyNumElements(unique(signatures),nchoosek(d,dimension)*2^(d-dimension));
                    [~,~,group]=unique(patterns);
                    test.verifyEqual(accumarray(group(:),1),repmat(2^(d-dimension),nchoosek(d,dimension),1));
                end
            end
        end

        function nativeCompatibilityMethodsMapGeometryAndReferenceUnits(test)
            mesh=mdemat.data.mesh.Triangulation([0,0;1.3,.1;.2,.9;1.4,1.2],[1,2,3;2,4,3]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("triangle",2));
            scalar=@(X)1+X(1,:)+X(1,:).^2+3*X(1,:).*X(2,:)+2*X(2,:).^2;
            field=@(X)[scalar(X);(1+2i)*scalar(X)];c=space.fit(field);xi=[.11,.29,.37;.17,.23,.12];ids=[2,1,2];
            expected=space.feval(field,xi,EI=ids);test.verifyEqual(space.eval(xi,c,EI=ids),expected,AbsTol=3e-12);
            selected=c(space.dofIndices(ids),:);test.verifyEqual(space.eval(xi,selected,EI=ids,coefficientLayout='selected'),expected,AbsTol=3e-12);
            test.verifyEqual(space.eval([],c),space.feval(field,[]),AbsTol=4e-12);
            test.verifyEqual(space.diff(xi,c,[0,0],EI=ids),expected,AbsTol=3e-12);
            first=zeros(size(xi,2)*numel(ids),1);mixed=first;
            for k=1:numel(ids)
                g=space.cellGeometry(ids(k));X=g.Origin+g.Jacobian*xi;
                gradient=[1+2*X(1,:)+3*X(2,:);3*X(1,:)+4*X(2,:)];rows=(k-1)*size(xi,2)+(1:size(xi,2));
                first(rows)=gradient.'*g.Jacobian(:,1);mixed(rows)=g.Jacobian(:,1).'*[2,3;3,4]*g.Jacobian(:,2);
            end
            test.verifyEqual(space.diff(xi,c(:,1),[1,0],EI=ids),first,AbsTol=3e-11);
            test.verifyEqual(space.diff(xi,c(:,1),[1,1],EI=ids),mixed,AbsTol=3e-11);
            linear=@(X)1+.7*X(1,:)-.2*X(2,:);average=zeros(3,1);
            for k=1:3,average(k)=linear(mean(mesh.Vertices(mesh.Elements(ids(k),:),:),1).');end
            test.verifyEqual(space.mean(linear,EI=ids),average,AbsTol=4e-14);
            test.verifyEqual(space.referenceIntegral(linear,EI=ids),average/2,AbsTol=4e-14);
            test.verifyError(@()space.fit(field,X=zeros(2,3)),'mdemat:fem:CanonicalInterpolation');
        end

        function nativeIntervalTriangulationUsesCenteredReferenceCell(test)
            mesh=mdemat.data.mesh.Triangulation([2;5;9],[1,2;2,3]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("interval",2));
            xi=[-.5,0,.5];expected=[5;7;9;2;3.5;5];
            test.verifyEqual(space.feval(@(X)X,xi,EI=[2,1]),expected,AbsTol=2e-14);
            c=space.fit(@(X)X.^2);test.verifyEqual(space.eval(xi,c,EI=[2,1]),expected.^2,AbsTol=2e-12);
            test.verifyEqual(space.mean(@(X)X,EI=[2,1]),[7;3.5],AbsTol=2e-14);
            test.verifyEqual(space.referenceIntegral(@(X)X,EI=[2,1]),[7;3.5],AbsTol=2e-14);
            packed=@(X)reshape([X(:).^2,(1+2i)*X(:).^2],[],1);
            fitted=space.fit(packed);
            test.verifyEqual(space.eval(xi,fitted,EI=[2,1]),[expected.^2,(1+2i)*expected.^2],AbsTol=3e-12);
            incidence=mdemat.common.fem.incidentDofs(space,[6,1,6]);
            test.verifyEqual(incidence.Cells,[2;1;2]);test.verifyEqual(incidence.LocalDofs,[3;1;3]);test.verifyEqual(incidence.Offsets,[1;2;3;4]);
        end

        function derivativeFitRequiresExplicitJetAndPreservesCompiledPath(test)
            mesh=mdemat.data.mesh.Grid({[-.3,.2,1]});
            native=mdemat.common.fem.Space(mesh,mdemat.common.fem.hermiteElement("interval"));
            jet=struct('Value',@(X)X.^3,'Gradient',@(X)3*X.^2,'Hessian',@(X)6*X);
            test.verifyError(@()native.fit(jet.Value),'mdemat:fem:MissingJet');
            c=native.fit(jet);xi=[-.31,.13,.29];X=native.feval(@(X)X,xi);
            test.verifyEqual(native.eval(xi,c),X.^3,AbsTol=5e-13);
            old=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(1,2));
            coefficients=old.fit(@(X)X.^2);test.verifyEqual(old.eval(xi,coefficients),old.feval(@(X)X.^2,xi),AbsTol=3e-14);
            test.verifyEqual(old.eval([],coefficients),old.eval(old.Element.Volume.Nodes,coefficients));
        end

        function translatedTinyGridUsesProvenAffineEntityMeasures(test)
            mesh=mdemat.data.mesh.Grid.uniform([1e5,1e5+1e-6,-2e5,-2e5+2e-6],[7,3]);
            scalar=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("quadrilateral",2));
            cell=9;g=scalar.cellGeometry(cell);J=mesh.computeElementJacobians(cell);
            test.verifyEqual(g.Jacobian,J);
            rounded=g.Vertices(:,2)-g.Vertices(:,1);
            test.verifyGreaterThan(abs(rounded(1)-J(1,1))/J(1,1),1e-7);
            referenceJet=struct('Value',@(xi)xi(1,:),'ReferenceCoordinates',true);
            local=mdemat.common.fem.applyElementDofs(scalar.Element.Recipe,g,referenceJet);
            c=zeros(scalar.NGlobalDofs,1);c(scalar.dofIndices(cell))=local;xi=[-.31,.13;.17,-.23];
            gradient=mdemat.common.fem.evaluateGradient(scalar,c,xi,elements=cell);
            test.verifyEqual(reshape(gradient,2,[]),repmat([1/J(1,1);0],1,2),RelTol=3e-13,AbsTol=1e-4);
            test.verifyEqual(scalar.diff(xi,c,[1,0],EI=cell),ones(2,1),AbsTol=3e-13);
            vector=mdemat.common.fem.Space(mesh,mdemat.common.fem.raviartThomasElement("quadrilateral",0));
            g=vector.cellGeometry(cell);topology=vector.Topology;flux=mdemat.common.fem.applyElementDofs(vector.Element.Recipe,g,[2;-3]);
            for row=1:vector.NLocalDofs
                q=vector.Element.Recipe.Dofs(row);entity=g.Entities{2}{q.EntityIndex};
                edge=J*(entity.ReferenceVertices(:,2)-entity.ReferenceVertices(:,1));
                expected=entity.Normal.'*[2;-3]*norm(edge);
                test.verifyEqual(flux(row),expected,RelTol=3e-13);
                test.verifyEqual(entity.Measure,norm(edge),RelTol=3e-14);
                test.verifyEqual(topology.Entities{2}(entity.EntityId).Measure,norm(edge),RelTol=3e-14);
            end
        end
    end
end
function z=lobatto(p)
switch p
    case 1,z=[-.5,.5];
    case 2,z=[-.5,0,.5];
    case 3,z=[-1,-1/sqrt(5),1/sqrt(5),1]/2;
    case 4,z=[-1,-sqrt(3/7),0,sqrt(3/7),1]/2;
end
end
