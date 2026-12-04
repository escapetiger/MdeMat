classdef TestMethodStageExtensions < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixtures(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')),'fixtures','methods')));
        end
    end
    methods (Test)
        function completePoissonUsesTheActualDerivedLinearComponent(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],4);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(1,2));
            linear=AlgebraDirectProbe(tol=1e-12);
            solver=mdemat.application.elliptic.createPoissonSolver(space,linearSolver=linear);
            problem=mdemat.application.elliptic.poissonProblem(-2,boundaryType="dirichlet", ...
                boundaryValue=@(X)X(1,:).^2);
            [value,report]=solver.solve(problem);X=space.Mesh.collocate(space.Element.Volume.Nodes);
            test.verifyEqual(space.eval(space.Element.Volume.Nodes,value.U),X(:).^2,AbsTol=3e-11);
            test.verifyTrue(report.Converged);test.verifyEqual(linear.Factors,1);test.verifyEqual(linear.Applies,1);
            solver.solve(problem);test.verifyEqual(linear.Factors,1);test.verifyEqual(linear.Applies,2);
            % External mutation must not redirect the application's next solve.
            linear.setLhs(2*linear.Lhs);
            [again,report]=solver.solve(problem);
            test.verifyEqual(again.U,value.U,AbsTol=3e-12);test.verifyTrue(report.Converged);
            test.verifyEqual(linear.Factors,2);
            iterative=AlgebraGmresProbe(tol=1e-12,restart=50,preconditioner="none");
            native=mdemat.application.elliptic.createPoissonSolver(space,linearSolver=iterative);
            [iterated,info]=native.solve(problem);
            test.verifyEqual(iterated.U,value.U,AbsTol=3e-11);test.verifyTrue(info.Converged);
            test.verifyEqual(iterative.Preparations,1);
            specialized=PoissonFactoryProbe(space);
            [special,~]=specialized.solve(problem);specialized.solve(problem);
            test.verifyEqual(special.U,value.U,AbsTol=3e-12);
            test.verifyEqual(specialized.FactoryCalls,1);
            test.verifyEqual(specialized.LinearProbe.Factors,1);
        end
        function distributedGuideRunsTheConcreteStageAndRestoresItsIdentity(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','doc')));
            result=MethodExtensions();
            test.verifyEqual(result.Difference,result.ExpectedDifference,AbsTol=5e-15);
            test.verifyEqual(result.AdjustedStages,1);test.verifyEqual(result.RestoredStages,1);
            test.verifyLessThan(result.ContinuationError,5e-15);test.verifyEqual(result.DeclaredOrder,2);
        end
        function derivedStudyExecutesRealCaseAssessmentAndSummary(test)
            study=DerivedCaseStudy({2,3});[values,total,report]=study.run();
            test.verifyEqual(values,{4;9});test.verifyEqual(total,13);
            test.verifyEqual(study.Calls,[2,2,1]);test.verifyEqual(report.CompletedCases,2);
            study.run();test.verifyEqual(study.Calls,[4,4,2]);
        end
        function gridSearchAndMappingOverridesReachRepeatedQueries(test)
            mesh=mdemat.data.mesh.Grid({[0,.2,1],[-2,-.3,2]});
            locator=GridLocatorStageProbe(mesh);X=[.1,.2,.8,-.1;-1,-.3,1,0];
            actual=locator.locate(X,batchSize=1);again=locator.locate(X);
            test.verifyEqual(actual,again);test.verifyEqual(actual.Cells,[1,1,2,3,4,4]);
            test.verifyEqual(actual.PointIndices,[1,2,2,2,2,3]);
            test.verifyEqual(actual.Offsets,[1,2,6,7,7]);
            test.verifyEqual(locator.CandidateCalls,8);test.verifyEqual(locator.MappingCalls,6);
        end
        function gridLookupKeepsAxisComplexityAndBoundaryAssociations(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],1e7);
            locator=GridLocatorStageProbe(mesh);
            result=locator.locate([0,.5,1],batchSize=1);
            test.verifyEqual(locator.CandidateCalls,3);
            test.verifyEqual(result.Cells,[1,5e6,5e6+1,1e7]);
            test.verifyEqual(result.Offsets,[1,2,4,5]);
        end
        function simplexPreparedAndBoundedFallbackHaveIdenticalIncidences(test)
            vertices=[0,0;1,0;0,1;1,0;1,1;0,1];
            mesh=mdemat.data.mesh.Triangulation(vertices,[1,2,3;4,5,6]);
            prepared=mdemat.common.geometry.SimplexPointLocator(mesh);
            fallback=mdemat.common.geometry.SimplexPointLocator(mesh,cacheBytes=0);
            X=[.2,.5,1.5;.2,.5,.5];
            a=prepared.locate(X,batchSize=1);b=fallback.locate(X,batchSize=1);
            test.verifyEqual(a,b);test.verifyEqual(a.Cells,[1,1,2]);
            test.verifyEqual(a.Offsets,[1,2,4,4]);test.verifyEqual(a.Outside,[false,false,true]);
            test.verifyGreaterThan(prepared.PreparedBytes,0);test.verifyEqual(fallback.PreparedBytes,0);
        end
        function queryBudgetNeverDiscardsAssociationsSilently(test)
            locator=mdemat.common.geometry.GridPointLocator(mdemat.data.mesh.Grid.uniform([0,1],3));
            test.verifyError(@()locator.locate(zeros(1,1000),maxBytes=128),'mdemat:geometry:PointLocationBudget');
        end
    end
end
