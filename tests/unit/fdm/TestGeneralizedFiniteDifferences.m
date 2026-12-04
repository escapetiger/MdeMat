classdef TestGeneralizedFiniteDifferences < matlab.unittest.TestCase
    methods (Test)
        function polynomialMomentsAndBothActionsAgreeInOneToThreeDimensions(test)
            for d=1:3
                mesh=cloudMesh(d,3);method=mdemat.common.fdm.GeneralizedLaplacianOperator(mesh);
                plan=method.Plan;X=plan.Points;u=polynomial(X);expected=2*sum(1:d)*ones(size(X,2),1);
                test.verifyEqual(method.apply(u),expected,AbsTol=2e-10);
                A=method.matrix();test.verifyTrue(issparse(A));
                test.verifyEqual(A*u,expected,AbsTol=2e-10);
                fields=[u,1i*u+1];test.verifyEqual(method.apply(fields),A*fields,AbsTol=3e-10);
                test.verifyEqual(method.apply(fields,operation="adjoint"),A'*fields,AbsTol=3e-10);
                test.verifyEqual(method.apply(fields,operation="transpose"),A.'*fields,AbsTol=3e-10);
                test.verifyLessThan(max(plan.MomentResidual),1e-10);
            end
        end
        function generalizedBoundaryRowsReproduceTrueNormalDerivative(test)
            mesh=cloudMesh(2,3);method=mdemat.common.fdm.GeneralizedLaplacianOperator(mesh);plan=method.Plan;X=plan.Points;
            ids=find(X(1,:)==0).';values=polynomial(X(:,ids));normals=repmat([-1;0],1,numel(ids));
            derivative=-1-2*X(1,ids).';
            s=struct('NodeIds',ids,'Normals',normals,'Alpha',2,'Beta',3,'Values',2*values+3*derivative);
            c=mdemat.common.fdm.boundaryRows(plan,s);
            test.verifyEqual(c.Matrix*polynomial(X),c.Values,AbsTol=2e-10);
            test.verifyFalse(any(c.IsDirichlet));
        end
        function periodicImagesShareVertexUnknownsWithoutLosingStencilRank(test)
            mesh=cloudMesh(2,2);method=mdemat.common.fdm.GeneralizedLaplacianOperator(mesh,periodic=true);
            p=method.Plan;test.verifyEqual(method.NRows,4);test.verifyNumElements(p.MeshVertexToNode,mesh.NVertices);
            test.verifyEqual(p.MeshVertexToNode(1),p.MeshVertexToNode(3));
            test.verifyEqual(p.MeshVertexToNode(1),p.MeshVertexToNode(7));
            test.verifyEqual(method.apply(ones(4,1)),zeros(4,1),AbsTol=2e-11);
            heat=mdemat.application.parabolic.FiniteDifferenceHeatSolver(mesh,operator=method);
            [u,r]=heat.solve(ones(4,1),.02,periodic=true,dt=.01);
            test.verifyTrue(r.Converged);test.verifyEqual(u.Values,ones(4,1),AbsTol=2e-10);
            test.verifyEqual(u.VertexToNode,p.MeshVertexToNode);test.verifyEqual(u.Coordinates,p.Points);
            tiny=mdemat.data.mesh.Triangulation((0:.25:1).'*1e-15,[(1:4).',(2:5).']);
            small=mdemat.common.fdm.GeneralizedLaplacianOperator(tiny,periodic=true);
            test.verifyEqual(small.NRows,4); % Coordinate tolerance follows physical scale.
        end
        function threePhysicalDifferenceApplicationsRetainBothActualMethods(test)
            meshes={mdemat.data.mesh.Grid.uniform([0,1,0,1],[4,4]),cloudMesh(2,4)};
            for k=1:2
                if k==1
                    [x,y]=ndgrid(meshes{k}.Vertices{:});X=[x(:),y(:)].';operator=mdemat.common.fdm.LaplacianOperator(meshes{k});
                else
                    operator=mdemat.common.fdm.GeneralizedLaplacianOperator(meshes{k});X=operator.Plan.Points;
                end
                exact=polynomial(X);bc=boxData(X,@polynomial);forcing=-6*ones(size(exact));
                solver=mdemat.application.elliptic.FiniteDifferencePoissonSolver(meshes{k},operator=operator);
                [u,r]=solver.solve(forcing,bc);test.verifyTrue(r.Converged);test.verifyTrue(solver.SpatialOperator==operator);
                test.verifyEqual(u.Values,exact,AbsTol=3e-9);
                [u,r]=mdemat.application.elliptic.solveFiniteDifferenceReactionDiffusion(meshes{k},forcing+exact.^3, ...
                    @(v)v.^3,@(v)3*v.^2,bc,initial=.8*exact);
                test.verifyTrue(r.Converged);test.verifyEqual(u.Values,exact,AbsTol=3e-9);
                [u,r]=mdemat.application.parabolic.solveFiniteDifferenceHeat(meshes{k},exact,.02,bc,forcing=forcing,dt=.01);
                test.verifyTrue(r.Converged);test.verifyEqual(u.Values,exact,AbsTol=3e-9);
            end
        end
        function periodicPoissonUsesItsActualLeftNullspaceAndDeclaredGauge(test)
            mesh=cloudMesh(2,4);operator=mdemat.common.fdm.GeneralizedLaplacianOperator(mesh,periodic=true);
            plan=operator.Plan;A=-operator.matrix();[left,~,~]=svd(full(A));
            exact=sin(2*pi*plan.Points(1,:)).'+cos(2*pi*plan.Points(2,:)).';
            n=operator.NRows;gauge=ones(1,n)/n;
            [u,r]=mdemat.application.elliptic.solveFiniteDifferencePoisson(mesh,A*exact,periodic=true,operator=operator, ...
                leftNullspace=left(:,end),rightNullspace=ones(n,1),gauge=gauge,gaugeValues=gauge*exact);
            test.verifyTrue(r.Converged);test.verifyEqual(u.Values,exact,AbsTol=3e-8);
        end
        function concreteStagesAndPrivateCacheFollowActualAlgorithmIdentity(test)
            mesh=cloudMesh(2,3);method=ScaledGeneralizedLaplacianProbe(mesh);X=method.Plan.Points;u=polynomial(X);
            test.verifyEqual(method.apply(u),12*ones(size(u)),AbsTol=2e-10);
            before=method.matrix();method.Scale=3;after=method.matrix();
            test.verifyEqual(full(after),1.5*full(before),AbsTol=2e-10);
            method.reset();test.verifyFalse(method.IsPrepared);test.verifyEqual(method.apply(u),18*ones(size(u)),AbsTol=3e-10);
        end
        function insufficientOrUnsupportedGeometryFailsWithoutReducingDegree(test)
            mesh=mdemat.data.mesh.Triangulation([0,0;1,0;0,1],1:3);
            method=mdemat.common.fdm.GeneralizedLaplacianOperator(mesh);
            test.verifyError(@()method.prepare(),'mdemat:fdm:GeneralizedRank');test.verifyFalse(method.IsPrepared);
            test.verifyError(@()mdemat.common.fdm.GeneralizedLaplacianOperator(mesh,location="cell"),'mdemat:fdm:GeneralizedLocation');
            test.verifyError(@()mdemat.common.fdm.GeneralizedLaplacianOperator(mesh,widths=5),'mdemat:fdm:GeneralizedStencil');
            test.verifyError(@()mdemat.common.fdm.GeneralizedLaplacianOperator(mesh,maxBytes=16),'mdemat:fdm:Capacity');
            test.verifyError(@()mdemat.common.fdm.GeneralizedLaplacianOperator(mesh,periodic=true),'mdemat:fdm:GeneralizedPeriodicity');
        end
        function modelCallbacksCannotCommitAgainstAChangedSpatialMethod(test)
            meshes={mdemat.data.mesh.Grid.uniform([0,1],4),cloudMesh(1,4)};
            for k=1:2
                if k==1,operator=MutableLaplacianProbe(meshes{k});
                else,operator=ScaledGeneralizedLaplacianProbe(meshes{k});operator.Scale=1;end
                method=mdemat.application.elliptic.FiniteDifferenceReactionDiffusionSolver(meshes{k},operator=operator);
                bc=struct('Axis',{1,1},'Side',{"lower","upper"},'Alpha',{1,1},'Beta',{0,0},'Values',{0,0});
                test.verifyError(@()method.solve(zeros(5,1),@changeSpatial,@(u)zeros(size(u)),bc), ...
                    'mdemat:fdm:ConfigurationChanged');
                test.verifyEmpty(fieldnames(method.Solution));test.verifyEqual(method.Status,"FAILED");
                [~,r]=method.solve(zeros(5,1),@(u)zeros(size(u)),@(u)zeros(size(u)),bc);test.verifyTrue(r.Converged);
            end
            function values=changeSpatial(u)
                operator.Scale=2;values=zeros(size(u));
            end
        end
        function neighborhoodsRespectDisconnectedComponentsEvenAtCoincidentVertices(test)
            source=cloudMesh(2,3);nv=source.NVertices;
            for gap=[0,1e-8]
                vertices=[source.Vertices;source.Vertices+[1+gap,0]];
                mesh=mdemat.data.mesh.Triangulation(vertices,[source.Elements;source.Elements+nv]);
                method=mdemat.common.fdm.GeneralizedLaplacianOperator(mesh);plan=method.Plan;
                test.verifyEqual(method.NRows,2*nv);
                for i=1:nv,test.verifyLessThanOrEqual(max(plan.Indices{i}),nv);end
                for i=nv+1:2*nv,test.verifyGreaterThan(min(plan.Indices{i}),nv);end
                test.verifyEqual(method.apply([2*ones(nv,1);5*ones(nv,1)]),zeros(2*nv,1),AbsTol=3e-10);
            end
            % Nearby nodes in another component cannot repair an insufficient
            % polynomial neighborhood on an isolated three-vertex triangle.
            mesh=mdemat.data.mesh.Triangulation([[0,0;.1,0;0,.1];source.Vertices+[.11,0]], ...
                [1,2,3;source.Elements+3]);
            method=mdemat.common.fdm.GeneralizedLaplacianOperator(mesh);
            test.verifyError(@()method.prepare(),'mdemat:fdm:GeneralizedRank');
        end
        function smoothManufacturedDirichletProblemConvergesUnderRefinement(test)
            counts=[4,8,16];errors=zeros(1,3);
            for k=1:numel(counts)
                mesh=cloudMesh(2,counts(k));method=mdemat.common.fdm.GeneralizedLaplacianOperator(mesh,polynomialDegree=3);
                X=method.Plan.Points;exact=sin(pi*X(1,:)).'.*sin(pi*X(2,:)).';bc=boxData(X,@(Y)sin(pi*Y(1,:)).'.*sin(pi*Y(2,:)).');
                [u,r]=mdemat.application.elliptic.solveFiniteDifferencePoisson(mesh,2*pi^2*exact,bc, ...
                    operator=method,polynomialDegree=3);
                test.verifyTrue(r.Converged);errors(k)=norm(u.Values-exact,Inf);
            end
            test.verifyLessThan(errors(3),errors(2));test.verifyGreaterThan(log2(errors(2)/errors(3)),1.3);
        end
    end
end
function mesh=cloudMesh(d,n)
axes=repmat({linspace(0,1,n+1)},1,d);blocks=cell(1,d);[blocks{:}]=ndgrid(axes{:});vertices=zeros(numel(blocks{1}),d);
for j=1:d,vertices(:,j)=blocks{j}(:);end
inside=all(vertices>0&vertices<1,2);
for j=1:d,vertices(inside,j)=vertices(inside,j)+.13/n*sin((1:sum(inside)).'+j);end
if d==1,cells=[(1:n).',(2:n+1).'];else,cells=delaunayn(vertices);end
mesh=mdemat.data.mesh.Triangulation(vertices,cells);
end
function u=polynomial(X)
u=ones(size(X,2),1);
for j=1:size(X,1),u=u+j*X(j,:).'+j*X(j,:).'.^2;end
end
function bc=boxData(X,fun)
bc=struct('Axis',{},'Side',{},'Alpha',{},'Beta',{},'Values',{});
for axis=1:size(X,1)
    for side=1:2
        ids=find(abs(X(axis,:)-(side-1))<1e-12);names=["lower","upper"];
        bc(end+1)=struct('Axis',axis,'Side',names(side),'Alpha',1,'Beta',0,'Values',fun(X(:,ids))); %#ok<AGROW>
    end
end
end
