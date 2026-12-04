classdef TestGeneralPdeGuides < matlab.unittest.TestCase
    methods (TestClassSetup)
        function guides(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','elliptic')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','parabolic')));
        end
    end
    methods (Test)
        function copiedExamplesRunWithoutADocumentationDirectory(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            folder=pwd;
            copyfile(fullfile(root,'toolbox','examples','+mdematstudy'),fullfile(folder,'+mdematstudy'));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
            for family=["elliptic","parabolic","hyperbolic"]
                destination=fullfile(folder,family);
                copyfile(fullfile(root,'toolbox','examples',family),destination);
                test.applyFixture(matlab.unittest.fixtures.PathFixture(destination));
            end
            destination=fullfile(folder,'methods');
            copyfile(fullfile(root,'tests','helpers','methodDemos','methods'),destination);
            test.applyFixture(matlab.unittest.fixtures.PathFixture(destination));
            test.verifyFalse(isfolder(fullfile(folder,'doc')));
            test.verifyEqual(string(which('mdematstudy.referenceSource')), ...
                string(fullfile(folder,'+mdematstudy','referenceSource.m')));
            test.verifyEqual(string(which('anisotropicEllipticExample')), ...
                string(fullfile(folder,'elliptic','anisotropicEllipticExample.m')));
            a=anisotropicEllipticExample(dimension=1,resolution=2);
            b=affineDiffusionExample(resolution=2);
            c=heatConservationStudy(resolution=2,finalTime=.0001);
            d=burgersExample(resolution=2,finalTime=0);
            e=meshSolversExample(resolution=2);
            for result={a,b,c,d}
                test.verifyNotEmpty(result{1}.Tables.Accuracy);
            end
            test.verifyNumElements(fieldnames(e.Solution),13);
            test.verifyFalse(isfolder(fullfile(folder,'doc')));
        end

        function twoMeshGeneralGuidesReturnPhysicalTablesWithoutSideEffects(test)
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            original=rng;figures=findall(groot,'Type','figure');before=path;
            for kind=["structured","unstructured"]
                text=evalc('elliptic=anisotropicEllipticExample(meshType=kind);');test.verifyEmpty(strtrim(text));
                test.verifyLessThan(max(elliptic.Tables.Accuracy.L2),2e-10);
                text=evalc('diffusion=affineDiffusionExample(meshType=kind,plot=false);');test.verifyEmpty(strtrim(text));
                test.verifyLessThan(max(diffusion.Tables.Accuracy.L2),2e-10);
                test.verifyEqual(string(diffusion.Tables.Accuracy.Method),["H1";"LDG"]);
                test.verifyEqual(diffusion.Tables.Accuracy.Properties.UserData.Time,.04);
            end
            test.verifyEqual(path,before);test.verifyEqual(rng,original);
            test.verifyEqual(findall(groot,'Type','figure'),figures);
            listing=dir(pwd);test.verifyEmpty(listing(~[listing.isdir]));
        end
        function exportedPrecisionRetainsExactMetadataAndValues(test)
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            elliptic=anisotropicEllipticExample(outputDirectory="elliptic");
            diffusion=affineDiffusionExample(outputDirectory="diffusion");
            for result={elliptic,diffusion}
                restored=mdemat.utils.io.readTables(result{1}.Manifest.ManifestFile);
                test.verifyEqual(restored,result{1}.Tables);
                test.verifyEqual(restored.Accuracy.Properties.UserData,result{1}.Tables.Accuracy.Properties.UserData);
            end
        end
        function eachMethodHasOneFigureAndTheCompletePhysicalMesh(test)
            visible=get(groot,'DefaultFigureVisible');before=findall(groot,'Type','figure');
            guard=onCleanup(@()restoreGraphics(visible,before)); %#ok<NASGU>
            set(groot,'DefaultFigureVisible','off');
            for guide={@anisotropicEllipticExample,@affineDiffusionExample}
                result=guide{1}(plot=true);
                created=setdiff(findall(groot,'Type','figure'),before);test.verifyNumElements(created,2);
                for figure=created.'
                    mesh=findall(figure,'Tag','MdeMatMesh');test.verifyNumElements(mesh,1);
                    for property={'XData','YData'}
                        values=get(mesh,property{1});values=values(isfinite(values));
                        test.verifyEqual(min(values),0,AbsTol=3e-14);test.verifyEqual(max(values),1,AbsTol=3e-14);
                    end
                end
                result.Visualization.finalize(force=true);
                test.verifyEqual(findall(groot,'Type','figure'),before);
            end
        end
    end
end
function restoreGraphics(visible,before)
delete(setdiff(findall(groot,'Type','figure'),before));set(groot,'DefaultFigureVisible',visible);
end
