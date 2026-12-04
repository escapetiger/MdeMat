classdef TestFiniteElementGuide < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableGuideAndExample(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','helpers','methodDemos','fem')));
        end
    end
    methods (Test)
        function copiedExampleNeedsNoDocumentationDirectory(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            destination=fullfile(pwd,'fem');copyfile(fullfile(root,'tests','helpers','methodDemos','fem'),destination);
            test.applyFixture(matlab.unittest.fixtures.PathFixture(destination));
            test.verifyEqual(string(which('unifiedFiniteElementsExample')),string(fullfile(destination,'unifiedFiniteElementsExample.m')));
            test.verifyFalse(isfolder(fullfile(pwd,'doc')));
            result=unifiedFiniteElementsExample();
            test.verifyLessThan(max(cell2mat(struct2cell(result.Details.Errors))),2e-8);
        end

        function bothMeshSelectionsKeepAllFiniteElementPatches(test)
            original=rng;
            for kind=["structured","unstructured"]
                result=unifiedFiniteElementsExample(meshType=kind,resolution=3,meshSeed=17);
                test.verifyEqual(result.MeshType,kind);
                test.verifyEqual(result.Problem,"fem");
                test.verifyLessThan(max(cell2mat(struct2cell(result.Details.Errors))),2e-8);
                test.verifyEqual(height(result.Tables.Diagnostics),6);
            end
            test.verifyEqual(rng,original);
        end

        function examplePlotOwnsOneFigureWithActualMesh(test)
            visible=get(groot,'DefaultFigureVisible');before=findall(groot,'Type','figure');
            guard=onCleanup(@()restoreFigures(visible,before)); %#ok<NASGU>
            set(groot,'DefaultFigureVisible','off');
            result=unifiedFiniteElementsExample(plot=true);
            created=setdiff(findall(groot,'Type','figure'),before);test.verifyNumElements(created,1);
            test.verifyEqual(result.Visualization.getFigure("cgPoisson"),created);
            test.verifyNumElements(findall(created,'Tag','MdeMatMesh'),1);
            result.Visualization.finalize(force=true);
            test.verifyEqual(findall(groot,'Type','figure'),before);
        end

        function representativeGuideIsSilentAndDoesNotWriteByDefault(test)
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            originalRng=rng;figures=findall(groot,'Type','figure');
            output=evalc('result=unifiedFiniteElementsExample();');test.verifyEmpty(strtrim(output));
            test.verifyLessThan(max(cell2mat(struct2cell(result.Details.Errors))),2e-8);
            test.verifyTrue(result.Report.CG.Converged);test.verifyTrue(result.Report.Mixed.Converged);test.verifyTrue(result.Report.DG.Converged);
            test.verifyEqual(rng,originalRng);test.verifyEqual(findall(groot,'Type','figure'),figures);
            listing=dir(pwd);test.verifyEmpty(listing(~[listing.isdir]));
        end
        function exampleExportsOnlyWhenExplicitlyRequested(test)
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            result=unifiedFiniteElementsExample();test.verifyFalse(isfolder('fem-output'));
            saved=unifiedFiniteElementsExample(outputDirectory="fem-output");
            path=fullfile('fem-output',saved.Manifest.Tables(1).CsvFile);test.verifyTrue(isfile(path));
            values=readtable(path);test.verifyEqual(height(values),numel(fieldnames(result.Details.Errors)));
            test.verifyEqual(mdemat.utils.io.readTables(saved.Manifest.ManifestFile),saved.Tables);
            test.verifyError(@() unifiedFiniteElementsExample(outputDirectory="fem-output"),'mdemat:io:FileExists');
        end
    end
end

function restoreFigures(visible,before)
delete(setdiff(findall(groot,'Type','figure'),before));set(groot,'DefaultFigureVisible',visible);
end
