classdef TestSpecularPhysicalFields < matlab.unittest.TestCase
    methods (TestClassSetup)
        function methodFixtures(test)
            folder=fileparts(fileparts(mfilename('fullpath')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(folder,'unit','fixtures','methods')));
        end
    end
    methods (Test)
        function invalidDerivedProjectionCannotAdvanceTheClock(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.1,.4,1]}), ...
                mdemat.common.fem.orthotopeExpansion(1,1));
            owner=SpecularProjectionProbe(space,mdemat.common.dae.structured.BeIntegrator(.1));
            p=mdemat.application.hyperbolic.specularTransportProblem([-1,1],[1;1]);
            owner.RejectInitial=true;
            test.verifyError(@()owner.solve(p,dt=.1),'mdemat:application:InvalidCandidate');
            test.verifyEqual(owner.ProjectionCalls,1);test.verifyEqual(owner.Integrator.Time.Now,0);
            test.verifyEqual(owner.Status,"FAILED");test.verifyEmpty(fieldnames(owner.Solution));
            owner.RejectInitial=false;[u,r]=owner.solve(p,dt=.1);
            test.verifyTrue(r.Time.Completed);test.verifyEqual(owner.ProjectionCalls,2);
            test.verifyEqual(u.U,[space.fit(1),space.fit(1)],AbsTol=8e-12);
        end

        function nativeRecipesRetainIndependentWeightedVelocityOrbits(test)
            V=sparse([-1,1,-2,2]);w=sparse([.125;.125;.375;.375]);
            constant=sparse([1;1;3;3]);
            elements={mdemat.common.fem.modalElement("interval",2), ...
                mdemat.common.fem.lagrangeElement("interval",2,conformity="L2"), ...
                mdemat.common.fem.hermiteElement("interval")};
            for k=1:numel(elements)
                space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.04,.2,.7,1]}),elements{k},conformity="L2");
                p=mdemat.application.hyperbolic.specularTransportProblem(V,constant,weights=w);
                for method=["sldg","uwdg"]
                    [u,r]=mdemat.application.hyperbolic.solveAdvection(p,space, ...
                        mdemat.common.dae.structured.BeIntegrator(17.3),method=method,dt=17.3);
                    plan=mdemat.common.fem.samplingPlan(space,5);
                    values=mdemat.common.fem.sampleField(space,u.U,plan,valueLayout="fieldsFirst");
                    test.verifyFalse(issparse(u.U));
                    test.verifyEqual(space.eval(plan.Nodes,u.U).',values,AbsTol=8e-11);
                    test.verifyEqual(values,repmat(full(constant),1,size(plan.Coordinates,2)),AbsTol=8e-11);
                    test.verifyEqual(r.InitialMass,2.5,AbsTol=8e-11);
                    test.verifyEqual(r.FinalMass,2.5,AbsTol=8e-11);
                    test.verifyEqual(r.VelocityWeights,full(w));
                    test.verifySize(u.U,[space.NGlobalDofs,4]);
                end
            end
        end

        function nativeModalAndNodalFieldsReflectBothPolynomialCoordinates(test)
            elements={mdemat.common.fem.modalElement("interval",2), ...
                mdemat.common.fem.lagrangeElement("interval",2,conformity="L2"), ...
                mdemat.common.fem.hermiteElement("interval")};
            for k=1:numel(elements)
                space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.04,.2,.7,1]}),elements{k},conformity="L2");
                p=mdemat.application.hyperbolic.specularTransportProblem([-1,1], ...
                    @(X)[1+X(1,:);2+3*X(1,:).^2],weights=[.5;.5]);
                u=mdemat.application.hyperbolic.solveAdvection(p,space, ...
                    mdemat.common.dae.structured.BeIntegrator(1),method="sldg",dt=1);
                plan=mdemat.common.fem.samplingPlan(space,5);x=plan.Coordinates(1,:);
                values=mdemat.common.fem.sampleField(space,u.U,plan,valueLayout="fieldsFirst");
                % At this half period, every backward characteristic uses
                % the opposite velocity at 1-x. No production folding or
                % source-selection helper is used to construct the oracle.
                test.verifyEqual(values,[2+3*(1-x).^2;2-x],AbsTol=8e-11);
            end
        end
    end
end
