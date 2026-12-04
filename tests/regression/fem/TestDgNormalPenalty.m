classdef TestDgNormalPenalty < matlab.unittest.TestCase
    % The switch chooses a trace; the physical penalty contracts with n.
    methods (Test)
        function simplexDirichletPenaltyGivesPositiveEnergyAndUniqueSolutions(test)
            for d=2:3
                space=boxSpace(d,2,1);mass=mdemat.common.fem.assembleMass(space);
                pair=mdemat.custom.dg.AdjointAssembly(space,'dirichlet',{'boundary','right';'left',''});
                D=pair.assemblePair(eye(d));A=sparse(space.NGlobalDofs,space.NGlobalDofs);
                for r=1:d
                    test.verifyEqual(full(mass*D{1,2}{r}),full(-(mass*D{2,1}{r})'),AbsTol=2e-11);
                    A=A-D{1,2}{r}*D{2,1}{r}-D{1,1}{r};
                end
                energy=full(mass*A);test.verifyEqual(energy,energy',AbsTol=2e-10);
                eigenvalues=eig((energy+energy')/2);singular=svd(full(A));
                test.verifyGreaterThan(min(eigenvalues),1e-10*max(eigenvalues));
                test.verifyGreaterThan(singular(end),1e-10*singular(1));
            end
        end
        function tetrahedralLinearAndQuadraticPatchesReachAllPoissonConsumers(test)
            for degree=1:2
                n=3-degree;space=boxSpace(3,n,degree);
                if degree==1
                    exact=@(X)1+.1*X(1,:)-.2*X(2,:)+.3*X(3,:);
                    gradient=@(X)repmat([.1;-.2;.3],1,size(X,2));force=0;
                else
                    exact=@(X)1+X(1,:).^2+2*X(2,:).^2+3*X(3,:).^2;
                    gradient=@(X)[2*X(1,:);4*X(2,:);6*X(3,:)];force=-12;
                end
                target=space.fit(exact);q=space.fit(gradient);
                p=mdemat.application.elliptic.poissonProblem(force,boundaryType="dirichlet",boundaryValue=exact);
                for name=["ldg","pdg"]
                    solver=mdemat.application.elliptic.createPoissonSolver(space,method=name);
                    [u,r]=solver.solve(p);test.verifyTrue(r.Converged);
                    test.verifyEqual(u.U,target,AbsTol=3e-8);test.verifyEqual(u.Q,q,AbsTol=3e-8);
                end
                for factory={@mdemat.application.elliptic.LdgScheme,@mdemat.application.elliptic.PdgScheme}
                    scheme=factory{1}(config=struct('force',force,'bc',exact,'nDims',3,'xBasisOrder',degree+1));
                    state=scheme.initialize(mdemat.custom.execution.SpatialState(space));state=scheme.step(state);
                    test.verifyEqual(state.Dofs.U,target,AbsTol=3e-8);
                end
            end
        end
        function actualLdgDiffusionDissipatesThePhysicalSimplexMassNorm(test)
            for d=2:3
                space=boxSpace(d,2,1);mass=mdemat.common.fem.assembleMass(space);
                assembly=mdemat.custom.dg.EllipticAssembly(space,'dirichlet',{'boundary','right';'left',''});
                generator=assembly.assembleMatrix(eye(d));energy=full(mass*generator);
                test.verifyLessThan(max(eig((energy+energy')/2)),-1e-10);
                initial=@(X)prod(sin(pi*X),1);c=space.fit(initial);
                problem=mdemat.application.parabolic.diffusionProblem(eye(d),initial,boundaryType="dirichlet",boundaryValue=0);
                solver=mdemat.application.parabolic.LdgDiffusionSolver(space,mdemat.common.dae.structured.BeIntegrator(.02));
                [u,r]=solver.solve(problem,dt=.01);test.verifyTrue(r.Time.Completed);
                test.verifyLessThan(real(u.U'*mass*u.U),real(c'*mass*c));
            end
        end
        function tensorNormalContractionIsPositiveForCompiledAndRecipeElements(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1,0,1],[2,2]);
            spaces={mdemat.common.fem.Space(grid,mdemat.common.fem.orthotopeExpansion(2,1)), ...
                mdemat.common.fem.Space(grid,mdemat.common.fem.modalElement("quadrilateral",1)),boxSpace(2,2,1)};
            % SPD, but its first row sum is negative: summing tensor flux
            % components instead of contracting with n gives a wrong sign.
            tensor=[1,-2;-2,5];
            for k=1:numel(spaces)
                space=spaces{k};mass=mdemat.common.fem.assembleMass(space);
                pair=mdemat.custom.dg.AdjointAssembly(space,'dirichlet',{'boundary','right';'left',''});
                D=pair.assemblePair(tensor);F=pair.assemblePair(@(~)tensor);penalty=sparse(space.NGlobalDofs,space.NGlobalDofs);
                for r=1:2
                    test.verifyEqual(full(D{1,1}{r}),full(F{1,1}{r}),AbsTol=3e-10);
                    penalty=penalty-mass*D{1,1}{r};
                end
                symmetric=full((penalty+penalty')/2);
                test.verifyGreaterThanOrEqual(min(eig(symmetric)),-1e-10);
                one=space.fit(1);traces=pair.assembleBoundaryPair(tensor,@(X)ones(1,size(X,2)));
                residual=zeros(space.NGlobalDofs,1);
                for r=1:2,residual=residual+D{1,1}{r}*one+traces{1,1}{r};end
                test.verifyEqual(full(residual),zeros(size(residual)),AbsTol=3e-10);
            end
        end
    end
end
function space=boxSpace(d,n,p)
mesh=mdemat.common.geometry.boxMesh(repmat([0,1],1,d),repmat(n,1,d),type="unstructured");
names=["interval","triangle","tetrahedron"];
space=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement(names(d),p));
end
