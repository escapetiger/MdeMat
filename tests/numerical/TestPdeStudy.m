classdef TestPdeStudy < matlab.unittest.TestCase
    methods(TestClassSetup)
        function examples(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox/examples')));
            for family=["elliptic","parabolic","hyperbolic"]
                test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples',family)));
            end
        end
    end
    methods(Test)
        function ellipticStudyMeasuresNonpolynomialSpatialOrder(test)
            for meshType=["structured","unstructured"]
                r=ellipticStudy(meshType=meshType,resolution=8,levels=3);
                test.verifyEqual(r.Report.Status,'COMPLETED');
                test.verifyEqual(r.Report.ScientificStatus,"CONTROLLED");
                test.verifyEqual([r.Details.Cases.Dt],[0,0,0]);
                test.verifyEqual([r.Details.Cases.FinalTime],[0,0,0]);
                test.verifyEqual([r.Details.Cases.TimeMethod],["none","none","none"]);
                test.verifyGreaterThan(r.Tables.Accuracy.L2Order(end),1.7);
                test.verifyEmpty(r.Visualization);test.verifyEmpty(fieldnames(r.Manifest));
            end
        end
        function diffusionSeparatesSpaceTimeAndJointStudies(test)
            a=diffusionStudy(experiment="space",resolution=4,levels=3);
            test.verifyTrue(all(a.Tables.Accuracy.IsolationPassed));
            test.verifyGreaterThan(a.Tables.Accuracy.L2Order(end),1.7);
            b=diffusionStudy(experiment="time",resolution=4,levels=3);
            test.verifyTrue(all(b.Tables.Accuracy.IsolationPassed));
            test.verifyGreaterThan(b.Tables.Accuracy.L2Order(end),.85);
            test.verifyLessThan(b.Tables.Accuracy.L2Order(end),1.15);
            test.verifyEqual(b.Tables.Accuracy.H,repmat(.25,3,1));
            c=diffusionStudy(experiment="joint",resolution=4,levels=3);
            test.verifyEqual(c.Tables.Accuracy.H,[.25;.125;.0625]);
            test.verifyEqual(c.Tables.Accuracy.Dt,[.005;.0025;.00125]);
            test.verifyEqual(c.Report.Mode,"joint");
            short=diffusionStudy(experiment="time",resolution=2,levels=2, ...
                finalTime=.001,dt=.005,codeVersion="explicit-source-sha");
            test.verifyEqual(short.Tables.Accuracy.Dt,[.001;.0005]);
            reports=[short.Report.Cases.InnerReport];
            test.verifyEqual([reports.Steps],[1,2]);
            test.verifyEqual(short.Tables.Accuracy.Properties.UserData.CodeVersion,"explicit-source-sha");
            definitions=short.Tables.Accuracy.Properties.UserData.CaseDefinitions;
            test.verifyEqual([definitions.Dt],[.001,.0005]);
            test.verifyTrue(all([definitions.TimeMethod]=="be"));
        end
        function boundaryExperimentsRespectEquationSpecificMathematics(test)
            a=ellipticStudy(experiment="boundary",dimension=2,resolution=4);
            test.verifyEqual(height(a.Tables.Boundary),5);
            test.verifyLessThan(max(a.Tables.Boundary.L2),.08);
            b=manufacturedBurgersStudy(experiment="boundary",resolution=4);
            test.verifyEqual(string(b.Tables.Boundary.Boundary),["periodic";"exterior"]);
            test.verifyTrue(all(isfinite(b.Tables.Boundary.L2)));
        end
        function exportedTablesKeepExactStudyMetadata(test)
            out=tempname;guard=onCleanup(@()remove(out));
            r=ellipticStudy(resolution=4,levels=2,outputDirectory=out);
            restored=mdemat.utils.io.readTables(r.Manifest.ManifestFile);
            test.verifyEqual(restored,r.Tables);
            b=ellipticStudy(experiment="boundary",dimension=2,resolution=2, ...
                outputDirectory=fullfile(out,'boundary'));
            restored=mdemat.utils.io.readTables(b.Manifest.ManifestFile);
            test.verifyEqual(restored,b.Tables);
            test.verifyEqual(restored.Boundary.Properties.UserData,b.Tables.Boundary.Properties.UserData);
        end
        function benchmarkRetainsRawSamplesWithoutClaimingOrder(test)
            r=ellipticStudy(experiment="benchmark",resolution=2,levels=2,repetitions=2);
            test.verifyEqual(height(r.Tables.Benchmark),4);
            test.verifyTrue(all(r.Tables.Benchmark.Seconds>0));
            test.verifyFalse(isfield(r.Tables,'Accuracy'));
            test.verifyEqual(r.Report.ScientificStatus,'TIMING_ONLY');
        end
    end
end
function remove(path)
if isfolder(path),rmdir(path,'s');end
end
