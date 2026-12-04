classdef TestDoCDiffusionGuide < matlab.unittest.TestCase
    methods (TestClassSetup)
        function guides(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','parabolic')));
        end
    end
    methods (Test)
        function porousMediumReferenceRejectsTouchingAndCrossingTheBoundary(test)
            limit=625/144-1;
            for finalTime=[limit,limit+eps(limit),2*limit]
                test.verifyError(@()porousMediumExample(finalTime=finalTime), ...
                    'mdemat:example:DoCReferenceDomain');
            end
        end
        function completeDefaultGuideUsesTheGenericPotentialApi(test)
            % Keep every example default: this caught a cancellation-induced
            % secant-bound failure only during installed-package validation.
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            result=[];text=evalc('result=heatConservationStudy();');
            test.verifyEmpty(strtrim(text));
            test.verifyEqual(result.Report.Status,'COMPLETED');
            test.verifyEqual(result.Solution.Time,.01);
            test.verifyEqual(result.Tables.Accuracy.Cells,12);
            test.verifyTrue(isempty(result.Details.Problem.Secant));
            test.verifyLessThan(abs(result.Report.MassChange),3e-12);
            test.verifyLessThan(result.Tables.Accuracy.L2,.003);
            listing=dir(pwd);test.verifyEmpty(listing(~[listing.isdir]));
        end
        function meshChoicesAreSilentPhysicalStudiesAndExportIsExplicit(test)
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            original=rng;figures=findall(groot,'Type','figure');
            for kind=["structured","unstructured"]
                before=path;r=[];text=evalc('r=heatConservationStudy(meshType=kind,resolution=4,finalTime=.001,plot=false);');
                test.verifyEmpty(strtrim(text));test.verifyEqual(path,before);
                expected='mdemat.data.mesh.Grid';if kind=="unstructured",expected='mdemat.data.mesh.Triangulation';end
                test.verifyClass(r.Details.Mesh,expected);test.verifyLessThan(abs(r.Report.MassChange),3e-12);
                test.verifyGreaterThan(r.Tables.Accuracy.L2,0);
            end
            listing=dir(pwd);test.verifyEmpty(listing(~[listing.isdir]));
            test.verifyEqual(rng,original);test.verifyEqual(findall(groot,'Type','figure'),figures);
            r=heatConservationStudy(resolution=4,finalTime=.001,outputDirectory="precision");
            restored=mdemat.utils.io.readTables(r.Manifest.ManifestFile);
            test.verifyEqual(restored.Accuracy,r.Tables.Accuracy);
            porous=porousMediumExample(meshType="unstructured",resolution=6,finalTime=.001);
            test.verifyLessThan(abs(porous.Report.MassChange),3e-12);
            test.verifyTrue(all(isfinite(porous.Solution.U)));
        end
        function oneFieldOwnsOneFigureWithTheActualMesh(test)
            old=get(groot,'DefaultFigureVisible');figures=findall(groot,'Type','figure');
            guard=onCleanup(@()restore(old,figures)); %#ok<NASGU>
            set(groot,'DefaultFigureVisible','off');r=heatConservationStudy(resolution=4,finalTime=.001,plot=true);
            created=setdiff(findall(groot,'Type','figure'),figures);
            test.verifyNumElements(created,1);mesh=findall(created,'Tag','MdeMatMesh');
            test.verifyNumElements(mesh,1);
            x=get(mesh,'XData');test.verifyEqual(min(x(isfinite(x))),0,AbsTol=3e-15);
            test.verifyEqual(max(x(isfinite(x))),1,AbsTol=3e-15);
            test.verifyNotEmpty(r.Visualization);
        end
    end
end
function restore(visible,figures)
delete(setdiff(findall(groot,'Type','figure'),figures));set(groot,'DefaultFigureVisible',visible);
end
