classdef TestRecipeDgApplications < matlab.unittest.TestCase
    % Native P/Q recipe spaces must execute existing DG equations end to end.
    methods (Test)
        function modalSimplexAndNodalTensorSolveBothHistoricalPoissonSystems(test)
            meshes={skewMesh(),mdemat.data.mesh.Grid({[0,.2,.65,1],[0,.4,1]})};
            elements={mdemat.common.fem.modalElement("triangle",2), ...
                mdemat.common.fem.lagrangeElement("quadrilateral",2,conformity="L2",nodeSet="gauss")};
            value=@(x) 1+.3*x(1,:)-.7*x(2,:)+x(1,:).^2+2*x(2,:).^2;
            gradient=@(x) [2*x(1,:)+.3;4*x(2,:)-.7];
            for k=1:2
                s=mdemat.common.fem.Space(meshes{k},elements{k});problem=mdemat.application.elliptic.poissonProblem(-6,boundaryType="dirichlet",boundaryValue=value);
                exact=s.fit(value);q=s.fit(gradient);
                for method=["ldg","pdg"]
                    [u,r]=mdemat.application.elliptic.solvePoisson(problem,s,method=method);
                    test.verifyTrue(r.Converged);test.verifyLessThan(r.RelativeResidual,1e-9);
                    test.verifyEqual(u.U,exact,AbsTol=3e-9);test.verifyEqual(u.Q,q,AbsTol=2e-8);
                end
            end
        end

        function weakPairsUseActualCellMassAndPhysicalBoundaryTraces(test)
            s=mdemat.common.fem.Space(skewMesh(),mdemat.common.fem.modalElement("triangle",2));
            assembly=mdemat.custom.dg.AdjointAssembly(s,'dirichlet',{'allw','right';'left',''});
            f=@(x) 1+x(1,:)+2*x(2,:);A=[2,.3;.3,1.5];
            D=assembly.assemblePair(A);b=assembly.assembleBoundaryPair(A,f);c=s.fit(f);
            for r=1:2
                actual=D{2,1}{r}*c+b{2,1}{r};exact=s.fit(A(r,:)*[1;2]);
                test.verifyEqual(full(actual),exact,AbsTol=3e-10);
            end
            % Analytic Green identity for complementary biases and zero trace:
            % M*D12 = -(M*D21)' for A=I, before the explicit boundary lifts.
            D=assembly.assemblePair(eye(2));M=mdemat.common.fem.assembleMass(s);
            for r=1:2,test.verifyEqual(full(M*D{1,2}{r}),full(-(M*D{2,1}{r})'),AbsTol=3e-10);end
        end

        function conservativeVariableCoefficientDifferentiatesCoefficientTimesField(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.2,.6,1]}),mdemat.common.fem.modalElement("interval",2));
            assembly=mdemat.custom.dg.AdjointAssembly(s,'dirichlet',{'boundary','right';'left',''});
            A=@(x) 2+x(1,:);f=@(x) 1+x(1,:);D=assembly.assemblePair(A);b=assembly.assembleBoundaryPair(A,f);
            actual=D{2,1}{1}*s.fit(f)+b{2,1}{1};
            test.verifyEqual(actual,s.fit(@(x) 3+2*x(1,:)),AbsTol=3e-10);
        end

        function discontinuousTensorTraceUsesEachPhysicalSideAndConservesFlux(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.4,1]}),mdemat.common.fem.modalElement("interval",0));
            assembly=mdemat.custom.dg.AdjointAssembly(s,'dirichlet',{'','central';'central',''});
            A=reshape([2,5],1,1,2);D=assembly.assemblePair(A);b=assembly.assembleBoundaryPair(A,@(x) ones(size(x)));
            derivative=D{2,1}{1}*s.fit(1)+b{2,1}{1};
            test.verifyEqual(derivative,[(3.5-2)/.4;(5-3.5)/.6],AbsTol=2e-12);
            test.verifyEqual(s.integrationWeights().'*derivative,3,AbsTol=2e-12);
        end

        function translatedPeriodicPoissonUsesPhysicalGaugeAndRejectsSourceDefect(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.13,.5,.8,1]}),mdemat.common.fem.modalElement("interval",4));
            value=@(x) x(1,:).^2.*(1-x(1,:)).^2-1/30;
            problem=mdemat.application.elliptic.poissonProblem(@(x) -2+12*x(1,:)-12*x(1,:).^2);
            for method=["ldg","pdg"]
                [u,r]=mdemat.application.elliptic.solvePoisson(problem,s,method=method);
                test.verifyEqual(u.U,s.fit(value),AbsTol=2e-8);test.verifyEqual(r.PhysicalMean,0,AbsTol=2e-11);
            end
            test.verifyError(@() mdemat.application.elliptic.solvePoisson(mdemat.application.elliptic.poissonProblem(1),s), 'mdemat:elliptic:IncompatiblePeriodicForce');
        end

        function existingAdvectionAndDiffusionAppsEvolveRecipeSpaces(test)
            meshes={skewMesh(),mdemat.data.mesh.Grid.uniform([0,1,0,1],[2,2])};
            elements={mdemat.common.fem.modalElement("triangle",2),mdemat.common.fem.lagrangeElement("quadrilateral",2,conformity="L2")};
            a=[.7;-.2];T=.02;initial=@(x) 1+x(1,:)+2*x(2,:);
            boundary=@(x,t) initial(x)-t*(a.'*[1;2]);
            for k=1:2
                s=mdemat.common.fem.Space(meshes{k},elements{k});
                p=mdemat.application.hyperbolic.advectionProblem(a,initial,boundaryType="dirichlet",boundaryValue=boundary);
                [u,r]=mdemat.application.hyperbolic.solveAdvection(p,s,mdemat.common.dae.structured.BeIntegrator(T),dt=.01);
                test.verifyTrue(r.Time.Completed);test.verifyEqual(u.U,s.fit(@(x) boundary(x,T)),AbsTol=3e-9);
                p=mdemat.application.parabolic.diffusionProblem(eye(2),initial,boundaryType="dirichlet",boundaryValue=initial);
                [u,r]=mdemat.application.parabolic.solveDiffusion(p,s,mdemat.common.dae.structured.BeIntegrator(T),dt=.01);
                test.verifyTrue(r.Time.Completed);test.verifyEqual(u.U,s.fit(initial),AbsTol=3e-9);
            end
        end

        function periodicUpwindMatchesIndependentFiniteVolumeBalance(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.2,.7,1]}),mdemat.common.fem.modalElement("interval",0));
            a=mdemat.custom.dg.UpwindAssembly(s,'periodic');D=a.assembleMatrix(1);
            c=s.fit(@(x) (x(1,:)<.2)+2*(x(1,:)>=.2&x(1,:)<.7)+4*(x(1,:)>=.7));
            expected=[(1-4)/.2;(2-1)/.5;(4-2)/.3];
            test.verifyEqual(D*c,expected,AbsTol=2e-12);
            W=s.integrationWeights();test.verifyEqual(W.'*(D*c),0,AbsTol=2e-12);
        end

        function weightedRecipeRetainsOneDimensionalGaugeAndDerivativeContract(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.2,.6,1]}),mdemat.common.fem.modalElement("interval",2));
            penalty={'boundary','right';'left',''};ordinary=mdemat.custom.dg.AdjointAssembly(s,'dirichlet',penalty);
            weighted=mdemat.custom.dg.WeightedAdjointAssembly(s,'dirichlet',penalty);D=ordinary.assemblePair(1);W=weighted.assembleWeightedPair(1,2);
            test.verifyEqual(full(W{1,2}{1}),full(-D{1,2}{1}),AbsTol=3e-11);
            test.verifyEqual(full(W{2,1}{1}),full(D{2,1}{1}),AbsTol=3e-11);
            test.verifyError(@() weighted.assembleWeightedPair(1,@(x) exp(x)), 'mdemat:fem:MissingWeightDerivative');
            W=weighted.assembleWeightedPair(1,@(x) exp(x),dWeight=@(x) exp(x));b=weighted.assembleWeightedBoundaryPair(1,@(x) exp(x),@(x) ones(size(x)));
            test.verifyEqual(W{2,1}{1}*s.fit(1)+b{2,1}{1},s.fit(-1),AbsTol=3e-10);
        end

        function tinyCooChunksPreserveRepeatedComplexContributions(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],4),mdemat.common.fem.modalElement("interval",2));
            A=mdemat.common.fem.assembleMass(s,coefficient=2+1i,elements=repmat([4,2,4,1],1,4));
            B=mdemat.common.fem.assembleMass(s,coefficient=2+1i,elements=repmat([4,2,4,1],1,4),maxBytes=2000);
            test.verifyEqual(full(A),full(B),AbsTol=2e-12);
        end
    end
end
function mesh=skewMesh()
mesh=mdemat.data.mesh.Triangulation([0,0;1.3,.2;1.1,1;.1,.8],[1,2,3;1,3,4]);
end
