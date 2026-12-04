classdef TestLdgGeneralDiffusion < matlab.unittest.TestCase
    % Physical balances use the actual weighted alternating gradient, not div(K*u).
    methods (Test)
        function reactionDecayKeepsIndependentFieldColumnsAndReusableOperators(test)
            s=intervalSpace("structured");one=mdemat.common.fem.interpolateField(s,1);
            solver=mdemat.application.parabolic.LdgReactionDiffusionSolver(s,density=2,reaction=3,dirichletFacets=[]);
            [u,r,h]=solver.solve([one,2*one],.04,dt=.01,storeHistory=true);
            factor=(1+.01*3/2)^(-4);
            test.verifyEqual(u.U,[one,2*one]*factor,AbsTol=2e-11);
            test.verifyEqual(r.FinalMass,[2,4]*factor,AbsTol=2e-11);
            test.verifyEqual(h.Coefficients(:,end),u.U(:));test.verifyFalse(r.ReusedSpatialOperators);
            [again,repeated]=solver.solve([one,2*one],.04,dt=.01);
            test.verifyEqual(again.U,u.U,AbsTol=2e-12);test.verifyTrue(repeated.ReusedSpatialOperators);
            solver.reset();test.verifyEmpty(solver.Mass);test.verifyEmpty(solver.Time);
        end
        function variableCoefficientMixedBoundaryIsAffineExactOnBothIntervalMeshes(test)
            for kind=["structured","unstructured"]
                s=intervalSpace(kind);[left,right]=endFacets(s);T=.04;
                initial=mdemat.common.fem.interpolateField(s,@(X)X(1,:,:));
                solver=mdemat.application.parabolic.LdgReactionDiffusionSolver(s,coefficient=@(X)1+X(1,:,:), ...
                    density=@(X)2+X(1,:,:),reaction=1,dirichletFacets=left,robinFacets=right,robinCoefficient=2);
                [u,r]=solver.solve(initial,T,dt=.02,dirichletTime=@(t,X)X(1,:,:)+t, ...
                    sourceTime=@(t,X)1+2*X(1,:,:)+t,robinTime=@(t,X)(4+2*t)*ones(1,size(X,2)));
                exact=mdemat.common.fem.interpolateField(s,@(X)X(1,:,:)+T);
                test.verifyEqual(u.U,exact,AbsTol=8e-11);test.verifyTrue(r.Completed);
                test.verifyEqual(u.Gradient(:,1,1),ones(size(initial)),AbsTol=2e-10);
                flux=mdemat.common.fem.interpolateField(s,@(X)1+X(1,:,:));
                test.verifyEqual(u.Flux(:,1,1),flux,AbsTol=2e-10);
            end
        end
        function anisotropicNaturalEvolutionWorksInTwoAndThreeDimensions(test)
            for d=[2,3]
                for kind=["structured","unstructured"]
                    bounds=repmat([0,1],1,d);counts=ones(1,d)*2;
                    mesh=mdemat.common.geometry.boxMesh(bounds,counts,type=kind,seed=13);
                    shapes=["quadrilateral","hexahedron"];if kind=="unstructured",shapes=["triangle","tetrahedron"];end
                    s=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement(shapes(d-1),1,conformity="L2"));
                    K=diag(1:d)+.1*ones(d);one=mdemat.common.fem.interpolateField(s,1);
                    solver=mdemat.application.parabolic.LdgReactionDiffusionSolver(s,coefficient=K,density=2,reaction=1, ...
                        dirichletFacets=[],neumannFacets=find(s.Topology.Facets.IsBoundary).');
                    [u,r]=solver.solve(one,.02,dt=.01,sourceTime=@(t,X)(3+t)*ones(1,size(X,2)));
                    test.verifyEqual(u.U,1.02*one,AbsTol=2e-10);test.verifyTrue(r.Completed);
                    test.verifyLessThan(norm(u.Flux(:)),2e-9);
                end
            end
        end
        function weakTimeBoundaryBroadcastsAndStopsAtTheAcceptedTime(test)
            s=intervalSpace("structured");[left,right]=endFacets(s);one=mdemat.common.fem.interpolateField(s,1);
            initial=mdemat.common.fem.interpolateField(s,@(X)X(1,:,:));
            solver=mdemat.application.parabolic.LdgReactionDiffusionSolver(s,dirichletFacets=left,neumannFacets=right);
            [u,r,h]=solver.solve([initial,2*initial],.2,dt=.01,maxAcceptedSteps=2,storeHistory=true, ...
                dirichletTime=@(t,X)cat(4,t*ones(1,size(X,2)),2*t*ones(1,size(X,2))), ...
                neumann=[1,2],source=[1,2]);
            test.verifyEqual(string(r.Status),"PARTIAL");test.verifyEqual(u.Time,.02,AbsTol=2e-15);
            test.verifyEqual(u.U,[initial+.02*one,2*(initial+.02*one)],AbsTol=2e-10);
            test.verifyEqual(h.Coefficients(:,end),u.U(:));
            test.verifyEqual(reshape(u.Gradient(:,1,:),s.NGlobalDofs,2),[one,2*one],AbsTol=3e-10);
        end
        function periodicGeneralFactoryPreservesCapacityMassAndDissipatesEnergy(test)
            s=intervalSpace("unstructured");model=mdemat.application.parabolic.reactionDiffusionProblem(1, ...
                @(X)1+.2*cos(2*pi*X(1,:,:)),density=2,boundaryType="periodic");
            [u,r,~,solver]=mdemat.application.parabolic.solveReactionDiffusion(model,s,.02,dt=.005);
            initial=s.fit(model.Initial);energy0=initial'*solver.Mass*initial/2;
            test.verifyTrue(r.Completed);test.verifyLessThan(r.Energy,energy0);
            test.verifyLessThan(abs(r.MassChange),2e-11);test.verifyEqual(u.Time,.02);
        end
        function invalidCapacityAndFailedCallbacksDoNotPoisonLaterRuns(test)
            s=intervalSpace("structured");one=mdemat.common.fem.interpolateField(s,1);
            test.verifyError(@()mdemat.application.parabolic.LdgReactionDiffusionSolver(s,density=0),'mdemat:application:Density');
            solver=mdemat.application.parabolic.LdgReactionDiffusionSolver(s,dirichletFacets=[]);
            test.verifyError(@()solver.solve(one,.01,sourceTime=@failedSource), ...
                'mdemat:test:DiffusionSource');
            test.verifyEqual(solver.Status,"FAILED");test.verifyEqual(solver.Time,0);
            [u,r]=solver.solve(one,.01,dt=.01);test.verifyTrue(r.Completed);
            test.verifyEqual(u.U,one,AbsTol=3e-12);
        end
        function compiledExpansionRetainsItsActualCoefficientFunctionals(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],4), ...
                mdemat.common.fem.orthotopeExpansion(1,2));
            initial=s.fit(1);solver=mdemat.application.parabolic.LdgReactionDiffusionSolver(s,dirichletFacets=[],reaction=2);
            [u,r]=solver.solve(initial,.02,dt=.01);
            test.verifyEqual(u.U,initial/(1+.01*2)^2,AbsTol=2e-11);
            test.verifyEqual(r.FinalMass,1/(1+.01*2)^2,AbsTol=2e-11);
            test.verifyTrue(r.Completed);
        end
    end
end
function s=intervalSpace(kind)
x=[0,.17,.55,1];
if kind=="structured",mesh=mdemat.data.mesh.Grid({x});
else
    mesh=mdemat.data.mesh.Triangulation(x(:),flipud([(1:3).',(2:4).']));
    mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh,[0,1]));
end
s=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1,conformity="L2"));
end
function [left,right]=endFacets(s)
f=s.Topology.Facets;left=find(f.IsBoundary.' & f.Normals(1,:)<0);right=find(f.IsBoundary.' & f.Normals(1,:)>0);
end
function value=failedSource(~,~) %#ok<STOUT>
error('mdemat:test:DiffusionSource','failed');
end
