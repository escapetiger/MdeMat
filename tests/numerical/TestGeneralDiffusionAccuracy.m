classdef TestGeneralDiffusionAccuracy < matlab.unittest.TestCase
    methods (Test)
        function backwardEulerHasFirstOrderAgainstPhysicalReactionSolution(test)
            mesh=mdemat.data.mesh.Grid({[0,.11,.37,.65,1]});dt=[.02,.01,.005];T=.08;
            for conformity=["H1","L2"]
                space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1,conformity=conformity));
                model=mdemat.application.parabolic.reactionDiffusionProblem(1,1,density=2,reaction=3,boundaryType="mixed");
                plan=mdemat.common.fem.samplingPlan(space,4);errors=zeros(size(dt));
                for j=1:numel(dt)
                    [u,report]=mdemat.application.parabolic.solveReactionDiffusion(model,space,T,dt=dt(j));
                    values=mdemat.common.fem.sampleField(space,u.U,plan,valueLayout="fieldsFirst");
                    exact=exp(-1.5*T)*ones(size(values));
                    assessment=mdemat.utils.analyze.weightedError(values,exact,plan.Weights);errors(j)=assessment.L2;
                    test.verifyTrue(report.Converged);
                end
                order=log(errors(1:end-1)./errors(2:end))/log(2);
                test.verifyGreaterThan(min(order),.96);test.verifyLessThan(max(order),1.01);
                test.verifyGreaterThan(min(errors),1e-5);
            end
        end
    end
end
