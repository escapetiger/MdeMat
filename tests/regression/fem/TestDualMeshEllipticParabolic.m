classdef TestDualMeshEllipticParabolic < matlab.unittest.TestCase
    % Physical patch solutions exercise actual complete methods on both meshes.
    methods (Test)
        function dgPoissonAndActualLegacySchemesPreserveTheirQuadraticPatch(test)
            [meshes,types]=twoMeshes();value=@(X)1+.3*X(1,:)-.4*X(2,:)+X(1,:).^2+2*X(2,:).^2;
            for k=1:2
                space=mdemat.common.fem.Space(meshes{k},mdemat.common.fem.modalElement(types(k),2));
                p=mdemat.application.elliptic.poissonProblem(-6,boundaryType="dirichlet",boundaryValue=value);
                expected=space.fit(value);
                for name=["ldg","pdg"]
                    solver=mdemat.application.elliptic.createPoissonSolver(space,method=name);
                    [u,r]=solver.solve(p);test.verifyTrue(r.Converged);test.verifyEqual(u.U,expected,AbsTol=3e-8);
                end
                factories={@mdemat.application.elliptic.LdgScheme,@mdemat.application.elliptic.PdgScheme};
                for j=1:numel(factories)
                    scheme=factories{j}(config=struct('bc',value,'force',-6,'nDims',2,'xBasisOrder',3));
                    state=mdemat.custom.execution.SpatialState(space);state=scheme.initialize(state);state=scheme.step(state);
                    test.verifyEqual(state.Dofs.U,expected,AbsTol=3e-8);
                end
            end
        end
        function conformingPoissonAndHeatUsePhysicalAnisotropicOperators(test)
            [meshes,types]=twoMeshes();A=[2,.3;.3,1.5];force=-2*(A(1,1)+2*A(2,2));
            value=@(X)1+X(1,:,:).^2+2*X(2,:,:).^2;
            for k=1:2
                space=mdemat.common.fem.Space(meshes{k},mdemat.common.fem.lagrangeElement(types(k),2));
                expected=mdemat.common.fem.interpolateField(space,value);
                poisson=mdemat.application.elliptic.ConformingPoissonSolver(space,coefficient=A);
                [u,r]=poisson.solve(force,dirichlet=value);
                test.verifyTrue(r.Converged);test.verifyEqual(u.U,expected,AbsTol=3e-9);
                heat=mdemat.application.parabolic.HeatSolver(space,coefficient=A);
                [u,r]=heat.solve(expected,.02,dt=.01,source=force,dirichlet=value);
                test.verifyTrue(r.Converged);test.verifyEqual(u.U,expected,AbsTol=3e-9);
            end
        end
        function mixedAndPlateMethodsChooseCompatibleCellsExplicitly(test)
            [meshes,types]=twoMeshes();pressure=@(X)1+X(1,:,:)+2*X(2,:,:);
            jet=struct('Value',@(X)1+X(1,:,:).^2-X(2,:,:).^2, ...
                'Gradient',@(X)cat(1,2*X(1,:,:),-2*X(2,:,:)), ...
                'Hessian',@(X)repmat([2,0;0,-2],1,1,size(X,2)));
            for k=1:2
                flux=mdemat.common.fem.Space(meshes{k},mdemat.common.fem.raviartThomasElement(types(k),0));
                scalar=mdemat.common.fem.Space(meshes{k},mdemat.common.fem.modalElement(types(k),0));
                mixed=mdemat.application.elliptic.MixedPoissonSolver(flux,scalar);
                [u,r]=mixed.solve(0,pressure=pressure);test.verifyTrue(r.Converged);
                test.verifyEqual(u.Sigma,mdemat.common.fem.interpolateField(flux,[-1;-2]),AbsTol=3e-9);
                test.verifyEqual(u.U,mdemat.common.fem.interpolateField(scalar,pressure),AbsTol=3e-9);
                if k==1,element=mdemat.common.fem.bognerFoxSchmitElement();else,element=mdemat.common.fem.morleyElement();end
                space=mdemat.common.fem.Space(meshes{k},element);
                plate=mdemat.application.elliptic.BiharmonicSolver(space);[u,r]=plate.solve(0,value=jet);
                test.verifyTrue(r.Converged);test.verifyEqual(u.U,mdemat.common.fem.interpolateField(space,jet),AbsTol=3e-8);
            end
        end
        function nonconformingMethodWorksOnUniformAndPerturbedTriangulations(test)
            for perturb=[false,true]
                mesh=triangleMesh(perturb);space=mdemat.common.fem.Space(mesh,mdemat.common.fem.crouzeixRaviartElement("triangle"));
                exact=@(X)1+X(1,:,:)-2*X(2,:,:);solver=mdemat.application.elliptic.NonconformingPoissonSolver(space);
                [u,r]=solver.solve(0,dirichlet=exact);test.verifyTrue(r.Converged);
                test.verifyEqual(u.U,mdemat.common.fem.interpolateField(space,exact),AbsTol=3e-9);
            end
        end
        function ldgDiffusionAndLegacyStagesEvolveTimeDependentQuadraticTrace(test)
            [meshes,types]=twoMeshes();value=@(X)1+X(1,:).^2+2*X(2,:).^2;T=.02;
            boundary=@(X,t)value(X)+6*t;
            for k=1:2
                space=mdemat.common.fem.Space(meshes{k},mdemat.common.fem.modalElement(types(k),2));
                problem=mdemat.application.parabolic.diffusionProblem(eye(2),value,boundaryType="dirichlet",boundaryValue=boundary);
                solver=mdemat.application.parabolic.LdgDiffusionSolver(space,mdemat.common.dae.structured.BeIntegrator(T));
                [u,r]=solver.solve(problem,dt=.01);test.verifyTrue(r.Time.Completed);
                test.verifyEqual(u.U,space.fit(@(X)boundary(X,T)),AbsTol=3e-8);
                scheme=mdemat.application.parabolic.LdgScheme(config=struct('diffusion',eye(2),'ic',value, ...
                    'bc',boundary,'nDims',2,'xBasisOrder',3,'tFinal',T,'dt',.01));
                state=mdemat.custom.execution.SpatialState(space);state=scheme.initialize(state);
                for step=1:2
                    state=scheme.preStep(state);state=scheme.step(state);state=scheme.postStep(state);
                end
                test.verifyEqual(state.Dofs.U,space.fit(@(X)boundary(X,T)),AbsTol=3e-8);
            end
        end
        function periodicSineMomentsResolveOnAsymmetricSimplicesWithoutChangingTheSource(test)
            mesh=mdemat.common.geometry.boxMesh([-1,1,-1,1],[4,4],type="unstructured",periodic=true,seed=9);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("triangle",1));
            source=@(X)2*pi^2*sin(pi*sum(X,1));problem=mdemat.application.elliptic.poissonProblem(source);
            [tiny,projection]=mdemat.application.elliptic.internal.projectSource(space,@(X)1e-14*source(X),periodic=true);
            compatibility=mdemat.application.elliptic.internal.periodicCompatibility(space,tiny,1e-10);
            test.verifyTrue(projection.Converged);test.verifyLessThan(abs(compatibility.ScaledIntegral),compatibility.ScaledAllowedDefect);
            for name=["ldg","pdg"]
                solver=mdemat.application.elliptic.createPoissonSolver(space,method=name);
                [u,r]=solver.solve(problem);test.verifyTrue(r.Converged);test.verifyLessThan(abs(r.ForcingIntegral),1e-9);
                test.verifyTrue(r.SourceProjection.Adaptive);test.verifyTrue(r.SourceProjection.Converged);
                test.verifyGreaterThan(r.SourceProjection.QuadratureDegree,2*space.Element.EmbeddedSuperdegree+2);
                test.verifyEqual(r.PhysicalMean,0,AbsTol=2e-10);test.verifyTrue(all(isfinite(u.U)));
                test.verifyError(@()solver.solve(mdemat.application.elliptic.poissonProblem(1)), ...
                    'mdemat:elliptic:IncompatiblePeriodicForce');
            end
            for factory={@mdemat.application.elliptic.LdgScheme,@mdemat.application.elliptic.PdgScheme}
                scheme=factory{1}(config=struct('force',source,'bc',[],'nDims',2,'xBasisOrder',2));
                state=mdemat.custom.execution.SpatialState(space);state=scheme.initialize(state);state=scheme.step(state);
                test.verifyEqual(space.integrationWeights().'*state.Dofs.U,0,AbsTol=2e-9);
                bad=factory{1}(config=struct('force',1,'bc',[],'nDims',2,'xBasisOrder',2));
                test.verifyError(@()bad.initialize(mdemat.custom.execution.SpatialState(space)), ...
                    'mdemat:elliptic:IncompatiblePeriodicForce');
            end
        end
    end
end
function [meshes,types]=twoMeshes()
meshes={mdemat.data.mesh.Grid.uniform([0,1,0,1],[2,2]),triangleMesh(true)};types=["quadrilateral","triangle"];
end
function mesh=triangleMesh(perturb)
[x,y]=ndgrid(linspace(0,1,3));vertices=[x(:),y(:)];
if perturb,vertices(5,:)=[.43,.57];end
cells=[1,2,5;1,5,4;2,3,6;2,6,5;4,5,8;4,8,7;5,6,9;5,9,8];
mesh=mdemat.data.mesh.Triangulation(vertices,cells);
end
