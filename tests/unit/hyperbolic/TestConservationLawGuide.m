classdef TestConservationLawGuide < matlab.unittest.TestCase
    methods (TestClassSetup)
        function guidePath(test)
            root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','hyperbolic')));
        end
    end
    methods (Test)
        function nearShockPhysicalErrorsUseTheMonotoneCharacteristicRoot(test)
            time=.99/(.3*pi);
            for meshType=["structured","unstructured"]
                value=burgersExample(degree=0,resolution=8,meshType=meshType, ...
                    finalTime=time,dt=.02,cfl=.2,plot=false);
                plan=mdemat.common.fem.samplingPlan(value.Details.Space,6);
                samples=mdemat.common.fem.sampleField(value.Details.Space,value.Solution.U, ...
                    plan,valueLayout="fieldsFirst");
                % Independent bracketed fzero (Brent interpolation) oracle;
                % do not reuse the example's bisection or a presumed FE value.
                reference=zeros(1,size(plan.Coordinates,2));
                for point=1:numel(reference)
                    x=plan.Coordinates(1,point);shifted=x-.8*time;
                    foot=fzero(@(xi)xi+.15*time*sin(2*pi*xi)-shifted, ...
                        [x-.95*time,x-.65*time],optimset('TolX',eps));
                    reference(point)=.8+.15*sin(2*pi*foot);
                end
                expected=mdemat.utils.analyze.weightedError(samples,reference,plan.Weights);
                test.verifyEqual(value.Solution.Time,time);
                test.verifyEqual(value.Tables.Accuracy.L1,expected.ComponentL1,AbsTol=3e-13);
                test.verifyEqual(value.Tables.Accuracy.L2,expected.ComponentL2,AbsTol=3e-13);
                test.verifyEqual(value.Tables.Accuracy.LInf,expected.ComponentLInf,AbsTol=3e-13);
                test.verifyEqual(value.Details.Assessment.ComponentL2,expected.ComponentL2,AbsTol=3e-13);
            end
        end

        function invalidPhysicalReferenceChoicesRaiseTheirActualErrors(test)
            test.verifyError(@()burgersExample(shock=true,dimension=2,plot=false), ...
                'mdemat:example:ConservationShock');
            test.verifyError(@()mdemat.application.experiment.validateRequest("coupledConservationExample", ...
                struct('shock',true)),'mdemat:experiment:UnknownParameter');
            test.verifyError(@()burgersExample(finalTime=2,plot=false), ...
                'mdemat:example:BurgersReference');
        end

        function physicalErrorTablesExportExactlyOnBothMeshFamilies(test)
            directory=tempname;guard=onCleanup(@()removeDirectory(directory));
            for meshType=["structured","unstructured"]
                value=coupledConservationExample(meshType=meshType,dimension=2, ...
                    resolution=2,finalTime=.002,plot=false,outputDirectory=directory);
                test.verifyEqual(value.Version,'1.0.0');
                test.verifySize(value.Solution.U,[value.Details.Space.NGlobalDofs,2]);
                test.verifySize(value.Tables.Accuracy,[2,7]);
                test.verifyEqual(value.Tables.Accuracy.Component,[1;2]);
                test.verifyTrue(all(isfinite(value.Tables.Accuracy.L2)));
                test.verifyGreaterThanOrEqual(min(value.Tables.Accuracy.L2),0);
                test.verifyTrue(isfile(value.Manifest.ManifestFile));
                restored=mdemat.utils.io.readTables(value.Manifest.ManifestFile);
                test.verifyEqual(restored,value.Tables);
                test.verifyEmpty(value.Visualization);
            end
        end
        function eachSystemComponentOwnsOneFigureWithMeshArtists(test)
            value=coupledConservationExample(dimension=2,resolution=1, ...
                finalTime=0,plot=true);
            viewer=value.Visualization;guard=onCleanup(@()viewer.finalize(force=true));
            test.verifyEqual(numel(viewer.Layouts),2);
            first=viewer.getFigure("component_1");second=viewer.getFigure("component_2");
            test.verifyTrue(isgraphics(first,'figure'));test.verifyTrue(isgraphics(second,'figure'));
            test.verifyNotEqual(first,second);
            test.verifyNotEmpty(findall(first,'Type','line'));
            test.verifyNotEmpty(findall(second,'Type','line'));
        end
        function shockGuidePublishesItsActualP0Specialization(test)
            value=burgersExample(shock=true,meshType="unstructured", ...
                resolution=8,finalTime=.002,plot=false);
            test.verifyEqual(value.Details.Space.Element.Degree,0);
            test.verifyEqual(value.Report.BoundaryType,"exterior");
            test.verifyEqual(value.Tables.Accuracy.Degree,0);
            test.verifyTrue(all(isfinite(value.Details.Assessment.ComponentL1)));
        end
    end
end
function removeDirectory(directory)
if isfolder(directory),rmdir(directory,'s');end
end
