classdef TestFdmExamples < matlab.unittest.TestCase
    % Real Cartesian/generalized examples share policy, not discretizations.
    properties (TestParameter)
        meshType={"structured","unstructured"}
    end
    methods (TestClassSetup)
        function enableExamples(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','elliptic')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','parabolic')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'benchmarks','fdm')));
        end
    end
    methods (Test)
        function manufacturedNonlinearPolynomialIsReproduced(test,meshType)
            original=rng;before=path;figures=findall(groot,'Type','figure');
            result=reactionDiffusionExample(meshType=meshType,meshSeed=17);
            test.verifyTrue(result.Report.Converged);
            test.verifyLessThan(result.Details.MaxError,2e-9);
            test.verifyEqual(result.Solution.Values,result.Details.Exact,AbsTol=2e-9);
            expected='mdemat.common.fdm.LaplacianOperator';
            if meshType=="unstructured",expected='mdemat.common.fdm.GeneralizedLaplacianOperator';end
            test.verifyClass(result.State.SpatialOperator,expected);
            test.verifyEqual(rng,original);test.verifyEqual(path,before);
            test.verifyEqual(findall(groot,'Type','figure'),figures);
        end
        function poissonRefinementUsesIndependentPhysicalSineReference(test,meshType)
            coarse=poissonExample(meshType=meshType,meshSeed=7,resolution=[8,6]);
            fine=poissonExample(meshType=meshType,meshSeed=7,resolution=[16,12]);
            test.verifyTrue(coarse.Report.Converged&&fine.Report.Converged);
            test.verifyLessThan(fine.Details.MaxError,coarse.Details.MaxError);
            X=fine.Details.Coordinates;
            independent=sin(pi*X(1,:).').*sin(pi*X(2,:).');
            test.verifyEqual(fine.Tables.Accuracy.LInf,norm(fine.Solution.Values-independent,Inf),AbsTol=eps);
            test.verifyLessThan(fine.Report.BoundaryResidualNorm,1e-10);
        end
        function periodicHeatUsesActualQuotientUnknowns(test,meshType)
            result=heatExample(meshType=meshType,meshSeed=5);
            X=result.Details.Coordinates;
            test.verifyEqual(result.Solution.Time,.1);
            test.verifyEqual(size(X,2),numel(result.Solution.Values));
            test.verifyLessThan(max(X),2*pi);
            test.verifyEqual(result.Details.Exact,exp(-.1)*sin(X.'),AbsTol=2e-15);
            test.verifyTrue(result.Report.Converged);
            test.verifyLessThan(result.Details.MaxError,.01);
            if meshType=="unstructured"
                plan=result.State.SpatialOperator.Plan;
                test.verifyEqual(X,plan.Points);
                test.verifyEqual(plan.MeshVertexToNode(1),plan.MeshVertexToNode(end));
            else
                h=2*pi/48;lambda=-4*sin(h/2)^2/h^2;
                exactDiscrete=sin(X.')/(1-.001*lambda)^100;
                test.verifyEqual(result.Solution.Values,exactDiscrete,AbsTol=3e-12);
            end
        end
        function sparseAndStencilBenchmarkRetainsComplexAdjoint(test,meshType)
            result=finiteDifferenceBenchmark(meshType=meshType,resolution=[8,6]);
            test.verifyLessThanOrEqual(result.Tables.Performance.RelativeDiscrepancy,1e-12);
            test.verifyLessThanOrEqual(result.Tables.Performance.AdjointRelativeDiscrepancy,1e-12);
            test.verifyGreaterThan(result.Tables.Performance.PlanSeconds,0);
            test.verifyGreaterThan(result.Tables.Performance.MatrixFreeActionSeconds,0);
            op=result.Details.SpatialOperator;A=op.matrix();n=size(A,1);
            u=sin((1:n).')+1i*cos((1:n).');v=cos((1:n).')-2i;
            test.verifyEqual(v'*op.apply(u),op.apply(v,operation="adjoint")'*u, ...
                AbsTol=1e-10*max(1,norm(A,'fro')*norm(u)*norm(v)));
        end
        function explicitTablesAndRealMeshGraphics(test,meshType)
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            visible=get(groot,'DefaultFigureVisible');before=findall(groot,'Type','figure');
            guard=onCleanup(@()restoreGraphics(visible,before)); %#ok<NASGU>
            set(groot,'DefaultFigureVisible','off');
            result=poissonExample(meshType=meshType,resolution=[8,6],plot=true,outputDirectory="precision");
            test.verifyEqual(mdemat.utils.io.readTables(result.Manifest.ManifestFile),result.Tables);
            figures=setdiff(findall(groot,'Type','figure'),before);test.verifyNumElements(figures,1);
            test.verifyNumElements(findall(figures,'Tag','MdeMatMesh'),1);
            result.Visualization.finalize(force=true);
        end
    end
end
function restoreGraphics(visible,before)
delete(setdiff(findall(groot,'Type','figure'),before));set(groot,'DefaultFigureVisible',visible);
end
