classdef TestGeneralElliptic < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixtures(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(mfilename('fullpath'))));
        end
    end
    methods (Test)
        function convectionIsThePhysicalAdvectiveForm(test)
            for kind=["structured","unstructured"]
                [s,~]=makeSpace(2,kind,"h1",2);
                u=mdemat.common.fem.interpolateField(s,@(X)1+X(1,:,:)+2*X(2,:,:));
                form=mdemat.common.fem.ConvectionForm(s,coefficient=[.3;-.2]);A=form.assemble();
                expected=mdemat.common.fem.assembleLoad(s,-.1);
                test.verifyEqual(A*u,expected,AbsTol=3e-12);
                trial=complex(sin((1:s.NGlobalDofs).'),cos((1:s.NGlobalDofs).'));
                test.verifyEqual(form.apply(trial),A*trial,AbsTol=4e-12);
                test.verifyEqual(form.apply(trial,action="adjoint"),A'*trial,AbsTol=4e-12);
                varying=mdemat.common.fem.ConvectionForm(s,coefficient=@(X)[1+X(1,:);2-X(2,:)]);
                test.verifyEqual(varying.assemble()*u,mdemat.common.fem.assembleLoad(s,@(X)5+X(1,:,:)-2*X(2,:,:)),AbsTol=4e-12);
            end
        end
        function variableTensorDriftReactionAndMixedRobinHaveAnExactPatch(test)
            for kind=["structured","unstructured"]
                for family=["h1","dg"]
                    [s,~]=makeSpace(2,kind,family,2);[D,N,R]=mixedFacets(s);
                    K=@tensor;u=@exact;
                    if family=="h1",solver=mdemat.application.elliptic.ConformingEllipticSolver(s,coefficient=K,reaction=@(X)1+X(1,:),drift=[.1;-.2],robinCoefficient=2);
                    else,solver=mdemat.application.elliptic.LdgEllipticSolver(s,coefficient=K,reaction=@(X)1+X(1,:),drift=[.1;-.2],robinCoefficient=2);end
                    [actual,report]=solver.solve(@forcing,dirichletFacets=D,dirichlet=u, ...
                        neumannFacets=N,neumann=@normalX,robinFacets=R,robin=@robinValue);
                    reference=mdemat.common.fem.projectField(s,u);
                    test.verifyTrue(report.Converged);test.verifyEqual(actual.U,reference,AbsTol=4e-9);
                    if family=="dg"
                        [xi,~]=mdemat.common.fem.referenceRule(s.Element.CellType,4);
                        gx=mdemat.common.fem.evaluateField(s,actual.Q(:,1),xi);
                        gy=mdemat.common.fem.evaluateField(s,actual.Q(:,2),xi);
                        X=zeros(s.NDims,size(xi,2),s.NMeshElements);
                        for e=1:s.NMeshElements,g=s.cellGeometry(e);X(:,:,e)=g.Origin+g.Jacobian*xi;end
                        test.verifyEqual(gx,reshape(2*X(1,:,:),size(gx)),AbsTol=5e-9);
                        test.verifyEqual(gy,reshape(4*X(2,:,:),size(gy)),AbsTol=5e-9);
                    end
                end
            end
        end
        function discontinuousConductivityUsesGradientRatherThanDivKu(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],2);
            s=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("interval",1));
            K=struct('Layout',"cell",'ElementIds',[2,1],'Values',reshape([4,2],1,1,2));
            solver=mdemat.application.elliptic.LdgEllipticSolver(s,coefficient=K,reaction=1);
            boundary=find(s.Topology.Facets.IsBoundary).';centers=facetCenters(s,boundary);
            D=boundary(centers<.5);N=boundary(centers>.5);
            u=@(X)X/2-(X>.5).*(X-.5)/4;
            [actual,report]=solver.solve(u,dirichletFacets=D,dirichlet=0,neumannFacets=N,neumann=1);
            test.verifyTrue(report.Converged);test.verifyEqual(actual.U,s.fit(u),AbsTol=3e-10);
            test.verifyEqual(actual.Flux,s.fit(1),AbsTol=3e-10);
        end
        function periodicPhysicalLdgConservesMassAndDissipatesEnergy(test)
            for kind=["structured","unstructured"]
                [s,~]=makeSpace(2,kind,"dg",1);
                a=mdemat.custom.dg.LdgEllipticAssembly(s,boundaryType="periodic", ...
                    coefficient=@(X)1+.2*sin(2*pi*X(1,:)));
                [A,M,info]=a.assembleSystem();one=s.fit(1);
                test.verifyTrue(info.SelfAdjoint);
                test.verifyLessThan(norm(A*one,Inf),2e-10*max(1,norm(A,Inf)));
                test.verifyLessThan(norm(one'*A,Inf),2e-10*max(1,norm(A,Inf)));
                values=sin((1:s.NGlobalDofs).'/7);dt=.01;next=(M+dt*A)\(M*values);
                test.verifyEqual(one'*M*next,one'*M*values,AbsTol=2e-11);
                test.verifyLessThanOrEqual(real(next'*M*next),real(values'*M*values)+2e-12);
                penalized=mdemat.custom.dg.LdgEllipticAssembly(s,boundaryType="periodic", ...
                    coefficient=@(X)1+.2*sin(2*pi*X(1,:)),interiorPenalty=.3);
                [P,~,penaltyInfo]=penalized.assembleSystem();
                test.verifyTrue(penaltyInfo.SelfAdjoint);
                test.verifyLessThan(norm(P*one,Inf),2e-10*max(1,norm(P,Inf)));
                test.verifyGreaterThanOrEqual(real(values'*(P-A)*values),-2e-11);
            end
        end
        function nonsymmetricNaturalNullspaceNeverUsesWrongCompatibility(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],4),mdemat.common.fem.lagrangeElement("interval",2));
            solver=mdemat.application.elliptic.ConformingEllipticSolver(s,drift=@(X)1+X);
            test.verifyError(@()solver.solve(0,dirichletFacets=[]),'mdemat:elliptic:NonselfadjointNullspace');
            coercive=mdemat.application.elliptic.ConformingEllipticSolver(s,drift=@(X)1+X,reaction=1);
            [value,report]=coercive.solve(1,dirichletFacets=[]);
            test.verifyTrue(report.Converged);test.verifyEqual(value.U,ones(s.NGlobalDofs,1),AbsTol=3e-10);
        end
        function realAssemblyStageAndItsCacheIdentityReachTheSolve(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],3),mdemat.common.fem.modalElement("interval",2));
            assembly=CountingEllipticAssembly(s);solver=mdemat.application.elliptic.LdgEllipticSolver(s,assembly=assembly);
            [a,~]=solver.solve(2);[b,~]=solver.solve(4);
            test.verifyEqual(assembly.CondensationCalls,1);test.verifyEqual(b.U,2*a.U,AbsTol=2e-11);
            assembly.Scale=2;[c,~]=solver.solve(2);
            test.verifyEqual(assembly.CondensationCalls,2);test.verifyEqual(c.U,.5*a.U,AbsTol=2e-11);
            solver.reset();[~,~]=solver.solve(2);test.verifyEqual(assembly.CondensationCalls,3);
        end
        function scalarProblemWrapperAndNonconformingFamilyKeepTheirMathematics(test)
            [~,mesh]=makeSpace(2,"unstructured","h1",1);
            s=mdemat.common.fem.Space(mesh,mdemat.common.fem.crouzeixRaviartElement("triangle"));
            u=@(X)1+X(1,:,:)+2*X(2,:,:);
            p=mdemat.application.elliptic.ellipticProblem(@(X)u(X)-.3,coefficient=[2,.2;.2,3], ...
                reaction=1,drift=[.1;-.2],dirichlet=u);
            [value,report]=mdemat.application.elliptic.solveElliptic(p,s);
            test.verifyTrue(report.Converged);test.verifyEqual(value.U,mdemat.common.fem.interpolateField(s,u),AbsTol=2e-9);
        end
        function oneAndThreeDimensionalNativeAndRecipePatchesAgree(test)
            for d=[1,3]
                for kind=["structured","unstructured"]
                    [s,~]=makeSpace(d,kind,"dg",1);
                    K=diag(2:1+d);u=@(X)1+sum(X,1);
                    solver=mdemat.application.elliptic.LdgEllipticSolver(s,coefficient=K,reaction=1);
                    [value,report]=solver.solve(u,dirichlet=u);
                    test.verifyTrue(report.Converged);test.verifyEqual(value.U,s.fit(u),AbsTol=3e-9);
                end
            end
            mesh=mdemat.data.mesh.Grid.uniform([0,1],3);
            s=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(1,2));
            solver=mdemat.application.elliptic.LdgEllipticSolver(s,coefficient=2,reaction=1);
            [value,report]=solver.solve(@(X)1+X,dirichlet=@(X)1+X);
            test.verifyTrue(report.Converged);test.verifyEqual(value.U,s.fit(@(X)1+X),AbsTol=2e-10);
            natural=mdemat.application.elliptic.LdgEllipticSolver(s,coefficient=2);
            [value,report]=natural.solve(0,dirichletFacets=[],meanValue=2);
            test.verifyTrue(report.Converged);test.verifyEqual(value.U,s.fit(2),AbsTol=2e-10);
        end
        function invalidPhysicalDataAndFacetSetsFailAtTheirBoundary(test)
            [s,~]=makeSpace(2,"structured","h1",1);
            vectorSpace=mdemat.common.fem.Space(s.Mesh,mdemat.common.fem.raviartThomasElement("quadrilateral",0));
            test.verifyError(@()mdemat.application.elliptic.ConformingEllipticSolver(vectorSpace),'mdemat:elliptic:ScalarSpace');
            test.verifyError(@()mdemat.application.elliptic.NonconformingEllipticSolver(vectorSpace),'mdemat:elliptic:ScalarSpace');
            test.verifyError(@()mdemat.application.elliptic.ConformingEllipticSolver(s,coefficient=[1,2;2,1]),'mdemat:application:Diffusivity');
            method=mdemat.application.elliptic.ConformingEllipticSolver(s,coefficient=@(X)-1);
            test.verifyError(@()method.solve(1),'mdemat:application:Diffusivity');
            ordinary=mdemat.application.elliptic.ConformingEllipticSolver(s);ids=find(s.Topology.Facets.IsBoundary).';
            test.verifyError(@()ordinary.solve(0,dirichletFacets=ids,robinFacets=ids(1)),'mdemat:elliptic:BoundaryOverlap');
            test.verifyError(@()ordinary.solve(0,dirichletFacets=[ids(1),ids(1)]),'mdemat:elliptic:BoundaryFacet');
            [s,~]=makeSpace(1,"structured","dg",1);a=mdemat.custom.dg.LdgEllipticAssembly(s);
            b=a.assembleLoad(0,dirichlet=[1,2],nFields=2);test.verifySize(b,[s.NGlobalDofs,2]);
            test.verifyError(@()a.assembleLoad([1,2],nFields=3),'mdemat:elliptic:FieldCount');
        end
    end
end
function [space,mesh]=makeSpace(d,kind,family,p)
bounds=repmat([0,1],1,d);resolution=2*ones(1,d);
mesh=mdemat.common.geometry.boxMesh(bounds,resolution,type=kind,periodic=true,seed=11);
if d==1,type="interval";elseif d==2&&kind=="structured",type="quadrilateral";
elseif d==2,type="triangle";elseif kind=="structured",type="hexahedron";else,type="tetrahedron";end
if family=="h1",element=mdemat.common.fem.lagrangeElement(type,p);else,element=mdemat.common.fem.modalElement(type,p);end
space=mdemat.common.fem.Space(mesh,element);
end
function [D,N,R]=mixedFacets(space)
ids=find(space.Topology.Facets.IsBoundary).';x=facetCenters(space,ids);
D=ids(abs(x(1,:))<1e-12);N=ids(abs(x(1,:)-1)<1e-12);R=setdiff(ids,[D,N],'stable');
end
function X=facetCenters(space,ids)
X=zeros(space.NDims,numel(ids));
for k=1:numel(ids),X(:,k)=mean(space.Topology.Entities{space.NDims}(ids(k)).Vertices,2);end
end
function K=tensor(X)
x=X(1,:);y=X(2,:);K=zeros(2,2,numel(x));K(1,1,:)=2+x;K(2,2,:)=3+y;K(1,2,:)=.2;K(2,1,:)=.2;
end
function v=exact(X),v=1+X(1,:).^2+2*X(2,:).^2;end
function f=forcing(X),x=X(1,:);y=X(2,:);f=-16-4*x-8*y+.2*x-.8*y+(1+x).*exact(X);end
function v=normalX(X),v=(2+X(1,:)).*(2*X(1,:))+.8*X(2,:);end
function v=robinValue(X),v=sign(2*X(2,:)-1).*(.4*X(1,:)+4*X(2,:).*(3+X(2,:)))+2*exact(X);end
