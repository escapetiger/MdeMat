classdef TestFemConvergenceEvidence < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableEvidenceAndExample(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'buildUtilities')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','helpers','methodDemos','fem')));
        end
    end
    methods (Test)
        function meshCompatibilityNeverSubstitutesAnElementFamily(test)
            test.verifyError(@()femConvergenceExample(meshType="unstructured", ...
                caseIds="bfs_quadrilateral",maxGlobalDofs=1), ...
                'mdemat:application:FemMeshCompatibility');
            result=femConvergenceExample(meshType="unstructured", ...
                maxGlobalDofs=1,failOnFailure=false);
            report=result.Report;
            test.verifyEqual(report.CatalogCases,29);
            test.verifyEqual(report.SelectedCases+numel(report.ExcludedCases),29);
            test.verifyTrue(all([report.ExcludedCases.CellType]=="quadrilateral"));
            test.verifyFalse(report.CompleteCatalog);
        end
        function triangularRefinementActuallyRunsOnPerturbedMeshes(test)
            original=rng;
            result=femConvergenceExample(meshType="unstructured",meshSeed=11, ...
                caseIds="cg_triangle_p1",levels=[2,4,8], ...
                maxExtraRefinements=0,failOnFailure=false);
            rows=result.Report.Measurements;
            test.verifyTrue(all([rows.Status]=="passed"));
            test.verifyTrue(all(isfinite([rows.L2])));
            test.verifyLessThan(rows(end).L2,rows(1).L2);
            test.verifyEqual(result.Report.Options.meshSeed,11);
            test.verifyEqual(rng,original);
        end
        function failuresRetainEveryAttemptAndWriteBeforeFinalError(test)
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            ids=["cg_quadrilateral_p1","rt_triangle_k0"];
            report=verifyFemConvergence(caseIds=ids,maxGlobalDofs=1,failOnFailure=false);
            test.verifyFalse(report.Passed);test.verifyEqual(report.CompletedCases,2);test.verifyEqual(numel(report.Measurements),6);
            test.verifyTrue(all([report.Measurements.Status]=="failed"));
            test.verifyTrue(all([report.Measurements.FailureIdentifier]=="mdemat:application:FemDofBudget"));
            test.verifyTrue(all([report.Measurements.GlobalDofs]>1));
            test.verifyFalse(isfile('failed-study.json'));
            test.verifyError(@() verifyFemConvergence(caseIds=ids,maxGlobalDofs=1,outputFile="failed-study.json"), 'mdemat:verify:FemConvergence');
            saved=jsondecode(fileread('failed-study.json'));test.verifyEqual(numel(saved.Measurements),6);test.verifyEqual(saved.FailedCases,2);
        end
        function explicitExportRoundtripsExactPrimitiveTables(test)
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            text=evalc('result=femConvergenceExample(caseIds="cg_quadrilateral_p1",maxGlobalDofs=1,failOnFailure=false);');
            test.verifyEmpty(strtrim(text));test.verifyFalse(isfolder('fem-convergence-output'));
            result=femConvergenceExample(outputDirectory="fem-convergence-output",caseIds="cg_quadrilateral_p1",maxGlobalDofs=1,failOnFailure=false);
            report=result.Report;manifest=result.Manifest;
            tables=mdemat.utils.io.readTables(manifest.ManifestFile);
            test.verifyEqual(tables.Measurements,report.Tables.Measurements);test.verifyEqual(tables.Summary,report.Tables.Summary);
            test.verifyTrue(all(tables.Measurements.Status=="failed"));
        end
    end
end
