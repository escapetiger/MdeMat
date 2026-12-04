classdef TestGeneralDiffusionEvolution < matlab.unittest.TestCase
    % Independent physical balances and manufactured mixed-boundary fields.
    methods (Test)
        function capacityReactionDecayUsesPhysicalMassAndAllColumns(test)
            s=intervalSpace();one=mdemat.common.fem.interpolateField(s,1);dt=.01;steps=4;
            solver=mdemat.application.parabolic.HeatSolver(s,density=2,reaction=3);
            [u,r,h]=solver.solve([one,2*one],dt*steps,dt=dt,dirichletFacets=[],storeHistory=true);
            factor=(1+dt*3/2)^(-steps);
            test.verifyEqual(u.U,[one,2*one]*factor,AbsTol=3e-12);
            test.verifyTrue(r.Converged);test.verifyEqual(u.Time,dt*steps);
            test.verifyEqual(h.Coefficients(:,end),u.U(:));
            test.verifyEqual(r.Energy,[1,4]*factor^2,AbsTol=3e-12);
        end
        function variableCapacityAndRobinRetainTheTimeDependentStrongLift(test)
            s=intervalSpace();[left,right]=endFacets(s);T=.06;
            initial=mdemat.common.fem.interpolateField(s,@(X)X(1,:,:));
            solver=mdemat.application.parabolic.HeatSolver(s,coefficient=@(X)1+X(1,:,:), ...
                density=@(X)2+X(1,:,:),reaction=1,robinFacets=right,robinCoefficient=2);
            [u,r]=solver.solve(initial,T,dt=.02,dirichletFacets=left, ...
                dirichletTime=@(t,X)t+X(1,:,:),dirichletTimeDerivative=@(~,X)ones(1,size(X,2)), ...
                sourceTime=@(t,X)1+2*X(1,:,:)+t,robinTime=@(t,X)(4+2*t)*ones(1,size(X,2)));
            exact=mdemat.common.fem.interpolateField(s,@(X)X(1,:,:)+T);
            test.verifyEqual(u.U,exact,AbsTol=3e-11);
            test.verifyTrue(r.Converged);test.verifyLessThan(r.BoundaryResidualNorm,1e-12);
        end
        function timeDependentNeumannAddsToTheVolumeSource(test)
            s=intervalSpace();[left,right]=endFacets(s);T=.06;
            initial=mdemat.common.fem.interpolateField(s,@(X)X(1,:,:));
            solver=mdemat.application.parabolic.HeatSolver(s);
            [u,r]=solver.solve(initial,T,dt=.02,dirichletFacets=[], ...
                source=@(X)X(1,:,:),neumannFacets=[left,right], ...
                neumannTime=@(t,X)(1+t)*(2*X(1,:,:)-1));
            test.verifyEqual(u.U,(1+T)*initial,AbsTol=3e-11);test.verifyTrue(r.Converged);
        end
        function generalFactoryRetainsStaticAndTimeDependentNeumannFacets(test)
            s=intervalSpace();[left,right]=endFacets(s);T=.06;
            initial=mdemat.common.fem.interpolateField(s,@(X)X(1,:));
            for timeDependent=[false,true]
                args=struct('boundaryType',"mixed",'neumannFacets',[left,right]);
                if timeDependent
                    args.source=@(X)X(1,:);
                    args.neumannTime=@(t,X)(1+t)*(2*X(1,:)-1);
                    expected=(1+T)*initial;
                else
                    args.neumann=@(X)2*X(1,:)-1;
                    expected=initial;
                end
                values=namedargs2cell(args);
                model=mdemat.application.parabolic.reactionDiffusionProblem(1,@(X)X(1,:),values{:});
                [u,r]=mdemat.application.parabolic.solveReactionDiffusion(model,s,T,dt=.02);
                test.verifyEqual(u.U,expected,AbsTol=3e-11);
                test.verifyEqual(u.Time,T);test.verifyTrue(r.Converged);
            end
        end
        function naturalSourcesAndReactionWorkOnBothTwoDimensionalMeshes(test)
            T=.03;
            for type=["structured","unstructured"]
                mesh=mdemat.common.geometry.boxMesh([0,1,0,1],[2,2],type=type,seed=11);
                cellType="quadrilateral";if type=="unstructured",cellType="triangle";end
                s=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement(cellType,1));
                one=mdemat.common.fem.interpolateField(s,1);
                solver=mdemat.application.parabolic.HeatSolver(s,coefficient=[2,.2;.2,1],density=2,reaction=1);
                [u,r]=solver.solve(one,T,dt=.01,dirichletFacets=[], ...
                    sourceTime=@(t,X)(3+t)*ones(1,size(X,2)), ...
                    neumannFacets=find(s.Topology.Facets.IsBoundary).',neumann=0);
                test.verifyEqual(u.U,(1+T)*one,AbsTol=4e-11);test.verifyTrue(r.Converged);
            end
        end
        function earlyStoppingUsesTheAcceptedBoundaryTime(test)
            s=intervalSpace();[left,right]=endFacets(s);initial=mdemat.common.fem.interpolateField(s,@(X)X(1,:,:));
            solver=mdemat.application.parabolic.HeatSolver(s,robinFacets=right,robinCoefficient=1);
            [u,r,h]=solver.solve(initial,.2,dt=.01,maxAcceptedSteps=2,dirichletFacets=left, ...
                dirichletTime=@(t,X)t+X(1,:,:),dirichletTimeDerivative=@(~,X)ones(1,size(X,2)), ...
                source=1,robinTime=@(t,X)(2+t)*ones(1,size(X,2)),storeHistory=true);
            test.verifyEqual(string(r.Status),"PARTIAL");test.verifyEqual(u.Time,.02,AbsTol=1e-15);
            test.verifyEqual(u.U,initial+.02,AbsTol=2e-11);test.verifyEqual(h.Coefficients(:,end),u.U(:));
        end
        function boundaryPartitionsAndMutableModelsFailExplicitly(test)
            s=intervalSpace();[left,right]=endFacets(s);initial=ones(s.NGlobalDofs,1);
            solver=mdemat.application.parabolic.HeatSolver(s,robinFacets=right,robinCoefficient=1);
            test.verifyError(@()solver.solve(initial,.01,dirichletFacets=[left,right]),'mdemat:parabolic:BoundaryOverlap');
            test.verifyError(@()solver.solve(initial,.01,dirichletFacets=left, ...
                neumannFacets=[left,left]),'mdemat:parabolic:BoundaryFacet');
            model=mdemat.application.parabolic.reactionDiffusionProblem(1,1);model.Unknown=3;
            test.verifyError(@()mdemat.application.parabolic.solveReactionDiffusion(model,s,.01), ...
                'mdemat:parabolic:InvalidProblem');
        end
        function generalConformingEntryValidatesPhysicalCoefficients(test)
            s=intervalSpace();model=mdemat.application.parabolic.reactionDiffusionProblem(1,1, ...
                density=2,reaction=3,boundaryType="mixed");
            [u,r]=mdemat.application.parabolic.solveReactionDiffusion(model,s,.02,dt=.01);
            test.verifyEqual(u.U,ones(s.NGlobalDofs,1)*(1+.01*3/2)^(-2),AbsTol=2e-12);
            test.verifyTrue(r.Converged);
            model.Density=-1;
            test.verifyError(@()mdemat.application.parabolic.solveReactionDiffusion(model,s,.01),'mdemat:application:Density');
        end
    end
end
function s=intervalSpace()
mesh=mdemat.data.mesh.Grid({[0,.17,.55,1]});
s=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1));
end
function [left,right]=endFacets(s)
f=s.Topology.Facets;left=find(f.IsBoundary.' & f.Normals(1,:)<0);right=find(f.IsBoundary.' & f.Normals(1,:)>0);
end
