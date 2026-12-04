classdef TestProblemDiscretizations < matlab.unittest.TestCase
    % One mathematical configuration remains fixed across actual methods.
    % Two-grid decay is an observed refinement check, not an asymptotic
    % convergence-order certificate. Nodal and quadrature norms stay distinct.
    properties(TestParameter)
        MeshType={"structured","unstructured"}
        Method={"fdm","h1","ldg"}
    end
    methods(TestClassSetup)
        function enableExamples(test)
            root=mdemat.utils.environment.toolboxRoot();
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples','elliptic')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples','parabolic')));
        end
    end
    methods(Test)
        function poissonChangesMethodWithoutChangingThePhysicalProblem(test,MeshType,Method)
            degree=[];if Method~="fdm",degree=2;end
            result=poissonExample(meshType=MeshType,method=Method,resolution=[6,5],degree=degree);
            definition=result.Details.ProblemDefinition;
            test.verifyEqual(definition.Domain,[0,1,0,1]);
            test.verifyEqual(definition.Boundary,"Homogeneous Dirichlet");
            test.verifyEqual(definition.Exact,"sin(pi*x)*sin(pi*y)");
            test.verifyLessThan(result.Tables.Accuracy.LInf,.15);
            test.verifyTrue(all(isfinite(result.Tables.Accuracy.LInf)));
            test.verifyEqual(result.Details.Solver.Method,Method);
            if Method=="fdm"
                test.verifyNotEmpty(result.Solution.Values);
                test.verifyEqual(result.Details.Discretization,"fdm");
            else
                space=result.Solution.Space;
                test.verifyEqual(result.Details.Discretization,"fem");
                expected="H1";if Method=="ldg",expected="L2";end
                test.verifyEqual(space.Conformity,expected);
                test.verifyEqual(result.Solution.U,reshape(result.Solution.U,[],1));
                test.verifySubstring(result.Tables.Accuracy.Properties.UserData.Norm,'physical quadrature');
            end
        end
        function periodicHeatChangesMethodWithoutChangingInitialOrBoundaryData(test,MeshType,Method)
            degree=[];if Method~="fdm",degree=2;end
            result=heatExample(meshType=MeshType,method=Method,resolution=16,degree=degree, ...
                finalTime=.02,dt=.002,integrator="be");
            definition=result.Details.ProblemDefinition;
            test.verifyEqual(definition.Domain,[0,2*pi]);
            test.verifyEqual(definition.Boundary,"Periodic");
            test.verifyEqual(definition.Initial,"sin(x)");
            test.verifyEqual(definition.Exact,"exp(-t)*sin(x)");
            test.verifyLessThan(result.Tables.Accuracy.LInf,.05);
            test.verifyEqual(result.Solution.Time,.02,AbsTol=eps);
            test.verifyEqual(result.Details.Solver.Method,Method);
            test.verifyEqual(result.Details.Solver.Integrator,"be");
        end
        function browserGroupsRealWorkflowsUnderMathematicalProblems(test)
            catalog=mdemat.application.experiment.exampleCatalog();
            test.verifyNumElements(catalog,31);
            visible=catalog([catalog.BrowserVisible]);
            test.verifyNumElements(visible,14);
            roles=string({catalog.Role});
            equations=unique(string({catalog(roles~="postprocess").EquationId}));
            test.verifyEqual(sort(string({visible.EquationId})),sort(equations));
            for entry=reshape(catalog,1,[])
                if entry.Role=="postprocess",continue;end
                owner=visible(string({visible.EquationId})==entry.EquationId);
                test.assertNumElements(owner,1);
                test.verifyEqual(entry.CanonicalId,owner.Id);
            end
            for name=["poissonExample","heatExample"]
                definition=catalog([catalog.Id]==name);
                test.verifyTrue(definition.BrowserVisible);
                method=definition.Parameters([definition.Parameters.Name]=="method");
                test.verifyEqual(method.Choices,["fdm","h1","ldg"]);
            end
            for name=["burgersExample","coupledConservationExample"]
                definition=mdemat.application.experiment.exampleDefinition(name);
                test.verifyTrue(definition.BrowserVisible);
                test.verifyEqual(definition.CanonicalId,name);
                test.verifyTrue(definition.Runnable);
            end
            test.verifyError(@()mdemat.application.experiment.exampleDefinition("conservationLawExample"), ...
                'mdemat:experiment:UnknownExample');
            child=mdemat.application.experiment.exampleDefinition("manufacturedBurgersStudy");
            test.verifyFalse(child.BrowserVisible);test.verifyEqual(child.CanonicalId,"burgersExample");
            test.verifyTrue(child.Runnable);test.verifyNotEmpty(child.WorkflowTitle);
            heat=mdemat.application.experiment.exampleDefinition("heatConservationStudy");
            porous=mdemat.application.experiment.exampleDefinition("porousMediumExample");
            test.verifyEqual(heat.CanonicalId,"heatExample");test.verifyFalse(heat.BrowserVisible);
            test.verifyEqual(porous.CanonicalId,porous.Id);test.verifyTrue(porous.BrowserVisible);
            test.verifyFalse(any([heat.Parameters.Name]=="caseName"));
            test.verifyFalse(any([porous.Parameters.Name]=="caseName"));
            postprocess=mdemat.application.experiment.exampleDefinition("mergePlasmaResults");
            test.verifyFalse(postprocess.BrowserVisible);
            test.verifyEqual(postprocess.Role,"postprocess");
            test.verifyEqual(postprocess.CanonicalId,postprocess.Id);
        end
        function finiteElementOnlyOptionsAreNeverSilentlyIgnored(test)
            test.verifyError(@()poissonExample(method="fdm",degree=2), ...
                'mdemat:example:InapplicableDegree');
            test.verifyError(@()heatExample(method="fdm",degree=2), ...
                'mdemat:example:InapplicableDegree');
        end
        function allMethodsConvergeOnTwoActualMeshRefinements(test,MeshType,Method)
            errors=zeros(1,2);degree=[];if Method~="fdm",degree=1;end
            for index=1:2
                count=4*2^(index-1);
                result=poissonExample(meshType=MeshType,method=Method, ...
                    resolution=[count,count],degree=degree);
                errors(index)=result.Tables.Accuracy.LInf;
                if Method=="fdm"
                    test.verifyEqual(result.Tables.Accuracy.Properties.UserData.Norm, ...
                        'Maximum over physical nodal samples');
                else
                    test.verifyEqual(result.Tables.Accuracy.Properties.UserData.Norm, ...
                        "Positive physical quadrature; sampled LInf");
                end
            end
            test.verifyGreaterThan(errors(1),0);
            test.verifyLessThan(errors(2),errors(1)/2, ...
                'The same sine-mode PDE must converge on actual mesh refinement.');
        end
        function heatSpaceRefinementKeepsTemporalErrorNegligible(test,MeshType,Method)
            errors=zeros(1,2);degree=[];if Method~="fdm",degree=1;end
            for index=1:2
                % Two short RK4 steps make temporal error negligible without
                % comparing different final times or changing the initial PDE.
                result=heatExample(meshType=MeshType,method=Method, ...
                    resolution=8*2^(index-1),degree=degree, ...
                    finalTime=.002,dt=.001,integrator="exrk4");
                errors(index)=result.Tables.Accuracy.LInf;
            end
            test.verifyGreaterThan(errors(1),0);
            test.verifyLessThan(errors(2),errors(1)/2);
        end
        function selectedTimeMethodReachesTheActualTimeIntegrator(test,Method)
            degree=[];if Method~="fdm",degree=1;end
            value=heatExample(method=Method,resolution=12,degree=degree, ...
                finalTime=.04,dt=.01,integrator="bdf2");
            report=value.Report;if isfield(report,'Execution'),report=report.Execution;end
            test.verifyEqual(string(report.InnerReport.Method),"bdf2");
            test.verifyEqual(value.Solution.Time,.04,AbsTol=eps);
            baseline=heatExample(method=Method,resolution=12,degree=degree, ...
                finalTime=.04,dt=.01,integrator="be");
            if Method=="fdm",a=value.Solution.Values;b=baseline.Solution.Values;
            else,a=value.Solution.U;b=baseline.Solution.U;end
            test.verifyGreaterThan(norm(a-b),1e-6, ...
                'Changing the time method must change the actual trajectory, not only its label.');
        end
    end
end
