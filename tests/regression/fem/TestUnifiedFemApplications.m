classdef TestUnifiedFemApplications < matlab.unittest.TestCase
    % Complete physical manufactured problems; compare the computed coefficients.
    methods (Test)
        function conformingQuadraticPoissonAndCrAffinePatch(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.17,.6,1]}),mdemat.common.fem.lagrangeElement("interval",2));
            exact=@(X) 1+.4*X(1,:,:)+X(1,:,:).^2;
            [u,r]=mdemat.application.elliptic.solveConformingPoisson(s,-2,dirichlet=exact);
            test.verifyEqual(u.U,mdemat.common.fem.interpolateField(s,exact),AbsTol=2e-10);test.verifyTrue(r.Converged);
            mesh=squareMesh();s=mdemat.common.fem.Space(mesh,mdemat.common.fem.crouzeixRaviartElement("triangle"));
            exact=@(X) 1+X(1,:,:)+2*X(2,:,:);
            [u,r]=mdemat.application.elliptic.solveNonconformingPoisson(s,0,dirichlet=exact);
            test.verifyEqual(u.U,mdemat.common.fem.interpolateField(s,exact),AbsTol=2e-10);test.verifyTrue(r.Converged);
        end

        function neumannCompatibilityAndPhysicalGauge(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.2,.55,1]}),mdemat.common.fem.lagrangeElement("interval",2));
            all=find(s.Topology.Facets.IsBoundary).';
            flux=@(X) 2*X(1,:,:);
            [u,r]=mdemat.application.elliptic.solveConformingPoisson(s,-2,dirichletFacets=[],neumannFacets=all,neumann=flux,meanValue=0);
            exact=mdemat.common.fem.interpolateField(s,@(X) X(1,:,:).^2-1/3);
            test.verifyEqual(u.U,exact,AbsTol=3e-10);test.verifyTrue(r.Converged);
            test.verifyError(@() mdemat.application.elliptic.solveConformingPoisson(s,1,dirichletFacets=[]), 'mdemat:elliptic:IncompatibleNeumannData');
        end

        function hermiteBeamHonorsNonzeroPhysicalDerivativeBoundary(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.23,.7,1]}),mdemat.common.fem.hermiteElement("interval"));
            jet=struct('Value',@(X) 1+X.^2+X.^3,'Gradient',@(X) reshape(2*X+3*X.^2,1,1,[]));
            [u,r]=mdemat.application.elliptic.solveBiharmonic(s,0,value=jet);
            test.verifyEqual(u.U,mdemat.common.fem.interpolateField(s,jet),AbsTol=3e-9);
            test.verifyTrue(r.Converged);test.verifyLessThan(r.BoundaryResidualNorm,1e-10);
        end

        function allPlateFamiliesPassNonzeroQuadraticPatch(test)
            jet=struct('Value',@(X) 1+X(1,:,:).^2-X(2,:,:).^2, ...
                'Gradient',@(X) cat(1,2*X(1,:,:),-2*X(2,:,:)), ...
                'Hessian',@(X) repmat([2,0;0,-2],1,1,size(X,2)));
            mesh=squareMesh();elements={mdemat.common.fem.morleyElement(),mdemat.common.fem.bellElement(),mdemat.common.fem.argyrisElement()};
            for k=1:numel(elements)
                s=mdemat.common.fem.Space(mesh,elements{k});[u,r]=mdemat.application.elliptic.solveBiharmonic(s,0,value=jet);
                test.verifyEqual(u.U,mdemat.common.fem.interpolateField(s,jet),AbsTol=2e-8);test.verifyTrue(r.Converged);
            end
            mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1],[2,2]);s=mdemat.common.fem.Space(mesh,mdemat.common.fem.bognerFoxSchmitElement());
            [u,r]=mdemat.application.elliptic.solveBiharmonic(s,0,value=jet);
            test.verifyEqual(u.U,mdemat.common.fem.interpolateField(s,jet),AbsTol=2e-8);test.verifyTrue(r.Converged);
        end

        function mixedPoissonComputesActualAffineFluxAndPressure(test)
            mesh=squareMesh();q=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("triangle",0));
            v=mdemat.common.fem.Space(mesh,mdemat.common.fem.raviartThomasElement("triangle",0));
            pressure=@(X) 1+X(1,:,:)+2*X(2,:,:);
            [u,r]=mdemat.application.elliptic.solveMixedPoisson(v,q,0,pressure=pressure);
            test.verifyEqual(u.Sigma,mdemat.common.fem.interpolateField(v,[-1;-2]),AbsTol=3e-10);
            test.verifyEqual(u.U,mdemat.common.fem.interpolateField(q,pressure),AbsTol=3e-10);
            test.verifyLessThan(r.ConservationResidualNorm,1e-10);test.verifyTrue(r.Converged);
        end

        function mixedAllFluxChecksCompatibilityAndPressureGauge(test)
            mesh=squareMesh();q=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("triangle",0));
            v=mdemat.common.fem.Space(mesh,mdemat.common.fem.raviartThomasElement("triangle",0));
            facets=find(v.Topology.Facets.IsBoundary).';
            [u,r]=mdemat.application.elliptic.solveMixedPoisson(v,q,0,pressureFacets=[],normalFacets=facets,normalFlux=0,meanPressure=2);
            test.verifyEqual(u.Sigma,zeros(v.NGlobalDofs,1),AbsTol=3e-10);
            test.verifyEqual(u.U,mdemat.common.fem.interpolateField(q,2),AbsTol=3e-10);test.verifyTrue(r.Converged);
            test.verifyError(@() mdemat.application.elliptic.solveMixedPoisson(v,q,1,pressureFacets=[],normalFacets=facets,normalFlux=0), 'mdemat:elliptic:IncompatibleNormalFlux');
        end

        function heatUsesPhysicalMassAndPreservesStaticSteadyState(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.2,.6,1]}),mdemat.common.fem.lagrangeElement("interval",2));
            f=@(X) 1+X(1,:,:).^2;initial=mdemat.common.fem.interpolateField(s,f);
            bc=mdemat.common.fem.dirichletConstraints(s,find(s.Topology.Facets.IsBoundary).',@(X) cat(4,f(X),2*f(X)));
            [u,r]=mdemat.application.parabolic.solveConformingHeat(s,[initial,2*initial],.03,dt=.01,constraints=bc,source=[-2,-4]);
            test.verifyEqual(u.U,[initial,2*initial],AbsTol=2e-9);test.verifyTrue(r.Converged);
        end

        function timeDependentDirichletIncludesMassLiftDerivative(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.2,.6,1]}),mdemat.common.fem.lagrangeElement("interval",2));
            initial=mdemat.common.fem.interpolateField(s,@(X) X(1,:,:).^2);
            [u,r]=mdemat.application.parabolic.solveConformingHeat(s,initial,.03,dt=.01,source=-1, ...
                dirichletTime=@(t,X) t+X(1,:,:).^2,dirichletTimeDerivative=@(t,X) 1+0*X(1,:,:));
            exact=mdemat.common.fem.interpolateField(s,@(X) .03+X(1,:,:).^2);
            test.verifyEqual(u.U,exact,AbsTol=3e-9);test.verifyTrue(r.Converged);
            test.verifyError(@() mdemat.application.parabolic.solveConformingHeat(s,initial,.03,dirichletTime=@(t,X) t+X(1,:,:).^2), 'mdemat:parabolic:BoundaryDerivative');
        end

        function heatDiscreteSineModeHasMassDependentDecay(test)
            n=8;h=1/n;s=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],n),mdemat.common.fem.lagrangeElement("interval",1));
            initial=mdemat.common.fem.interpolateField(s,@(X) sin(pi*X(1,:,:)));
            dt=.01;steps=3;lambda=6*(1-cos(pi*h))/(h*h*(2+cos(pi*h)));
            [u,r]=mdemat.application.parabolic.solveConformingHeat(s,initial,dt*steps,dt=dt);
            test.verifyEqual(u.U,initial/(1+dt*lambda)^steps,AbsTol=3e-9);
            test.verifyTrue(r.Converged);
        end

        function curlCurlPositiveShiftSolvesConstantCartesianField(test)
            mesh=squareMesh();
            for k=0:1
                s=mdemat.common.fem.Space(mesh,mdemat.common.fem.nedelecFirstElement("triangle",k));
                [u,r]=mdemat.application.electromagnetic.solveCurlCurl(s,[3;6],alpha=3,tangential=[1;2]);
                test.verifyEqual(u.U,mdemat.common.fem.interpolateField(s,[1;2]),AbsTol=2e-9);test.verifyTrue(r.Converged);
            end
        end
    end
end
function mesh=squareMesh()
mesh=mdemat.data.mesh.Triangulation([0,0;1,0;1,1;0,1],[1,2,3;1,3,4]);
end
