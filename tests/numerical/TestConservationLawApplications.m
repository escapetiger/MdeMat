classdef TestConservationLawApplications < matlab.unittest.TestCase
    methods (Test)
        function coupledSystemsWithSourcesAndExteriorDataAreExactOnBothMeshes(test)
            matrices={[.7,.2;.2,-.4],[.1,-.3;-.3,.6]};gradient=[1,2;-1,.5];ut=[.3;-.2];
            exact=@(X,t)[1;2]+gradient*X+ut*t;
            source=ut+matrices{1}*gradient(:,1)+matrices{2}*gradient(:,2);
            for type=["structured","unstructured"]
                mesh=mdemat.common.geometry.boxMesh([0,1,0,1],[2,2],type=type,seed=7);
                if type=="structured",cellType="quadrilateral";else,cellType="triangle";end
                s=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement(cellType,1));
                p=mdemat.application.hyperbolic.conservationLawProblem( ...
                    @(X,t,U)linearFlux(U,matrices), ...
                    @(X,t,L,R,n)repmat(norm(matrices{1},2)*abs(n(1))+norm(matrices{2},2)*abs(n(2)),1,size(X,2)), ...
                    @(X)exact(X,0),components=2,source=source,boundaryType="exterior", ...
                    boundaryState=@(X,t,U,n)exact(X,t));
                [solution,report]=mdemat.application.hyperbolic.solveConservationLaw(p,s,[0,.04],dt=.01);
                test.verifyEqual(report.Time.Status,'COMPLETED');
                test.verifyEqual(solution.U,s.fit(@(X)exact(X,.04)),AbsTol=3e-11);
                balanceAssembly=mdemat.custom.dg.ConservationLawAssembly(s,boundaryType="exterior");
                [~,balance]=balanceAssembly.residual(solution.U,.04,p);
                test.verifyEqual(balance.ConservationDefect,[0,0],AbsTol=3e-12);
            end
        end

        function smoothBurgersAndCoupledLinearFieldsConverge(test)
            resolutions=[8,16,32];errors=zeros(3,2);A=[.8,.3;.3,-.5];[Q,L]=eig(A);speed=diag(L);
            for k=1:3
                mesh=mdemat.data.mesh.Grid.uniform([0,1],resolutions(k));
                s=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("interval",1));
                final=.03;
                p=mdemat.application.hyperbolic.conservationLawProblem( ...
                    @(X,t,U)reshape(U.^2/2,1,1,[]), ...
                    @(X,t,L,R,n)max(abs(L),abs(R)),@(X).8+.15*sin(2*pi*X));
                value=mdemat.application.hyperbolic.solveConservationLaw(p,s,[0,final],dt=.001,cfl=.15);
                errors(k,1)=physicalError(s,value.U,@(X)burgersExact(X,final));
                p=mdemat.application.hyperbolic.conservationLawProblem( ...
                    @(X,t,U)reshape(A*U,2,1,[]), ...
                    @(X,t,L,R,n)repmat(max(abs(speed)),1,size(X,2)), ...
                    @(X)Q*[sin(2*pi*X);.6*cos(2*pi*X)],components=2);
                value=mdemat.application.hyperbolic.solveConservationLaw(p,s,[0,final],dt=.001,cfl=.15);
                errors(k,2)=physicalError(s,value.U,@(X)Q*[sin(2*pi*(X-speed(1)*final));.6*cos(2*pi*(X-speed(2)*final))]);
            end
            orders=log2(errors(1:end-1,:)./errors(2:end,:));
            test.verifyGreaterThan(min(orders,[],'all'),1.65);
            test.verifyLessThan(max(errors(end,:)),.01);
        end

        function burgersShockHasRankineHugoniotMassAndFiniteVolumeBounds(test)
            n=40;x=(0:n)/n;x(2:end-1)=x(2:end-1)+.15/n*sin(2*pi*(1:n-1)/n);x(n/2+1)=.5;
            meshes={mdemat.data.mesh.Grid({x}), ...
                mdemat.data.mesh.Triangulation(x(:),flipud([(1:n).',(2:n+1).']))};
            final=.02;
            for k=1:2
                s=mdemat.common.fem.Space(meshes{k},mdemat.common.fem.modalElement("interval",0));
                p=mdemat.application.hyperbolic.conservationLawProblem( ...
                    @(X,t,U)reshape(U.^2/2,1,1,[]), ...
                    @(X,t,L,R,n)max(abs(L),abs(R)),@(X)double(X<.5), ...
                    boundaryType="exterior",boundaryState=@(X,t,U,n)repmat(double(n(1)<0),1,size(X,2)));
                owner=mdemat.application.hyperbolic.ConservationLawSolver(s);
                [value,report]=owner.solve(p,[0,final],dt=.01,cfl=.3,history=true);
                state=s.eval(0,value.U);
                test.verifyGreaterThanOrEqual(min(state),-3e-13);
                test.verifyLessThanOrEqual(max(state),1+3e-13);
                test.verifyEqual(report.FinalMass,.5+.5*final,AbsTol=2e-10);
                % Shock speed (f(1)-f(0))/(1-0)=1/2; the two constant
                % boundary states remain outside the finite stencil cone.
                M=mdemat.common.fem.assembleMass(s);initial=s.fit(@(X)double(X<.5));
                energy=.5*(value.U'*M*value.U);initialEnergy=.5*(initial'*M*initial);
                test.verifyLessThanOrEqual(energy-initialEnergy,final/3+3e-12);
                test.verifyEqual(report.Time.History.State{end},value.U);
                test.verifyGreaterThan(report.Time.AcceptedSteps,1);
            end
        end
    end
end
function F=linearFlux(U,A)
F=zeros(size(U,1),numel(A),size(U,2));
for j=1:numel(A),F(:,j,:)=reshape(A{j}*U,size(U,1),1,[]);end
end
function value=burgersExact(X,t)
feet=X-.8*t;
for k=1:12
    residual=feet+t*(.8+.15*sin(2*pi*feet))-X;
    feet=feet-residual./(1+t*.3*pi*cos(2*pi*feet));
end
value=.8+.15*sin(2*pi*feet);
end
function error=physicalError(space,C,exact)
plan=mdemat.common.fem.samplingPlan(space,6);
numerical=mdemat.common.fem.sampleField(space,C,plan,valueLayout="fieldsFirst");
report=mdemat.utils.analyze.weightedError(numerical,exact(plan.Coordinates),plan.Weights);
error=report.L2;
end
