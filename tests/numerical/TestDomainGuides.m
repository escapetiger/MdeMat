classdef TestDomainGuides < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableInstalledStyleGuides(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','doc')));
        end
    end
    methods (Test)
        function publicMathAndApplicationGuidesReturnPlainScientificValues(test)
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            figures=findall(groot,'Type','figure'); originalRng=rng;
            math=FunctionsAndQuadrature();
            test.verifyEqual(math.ModalCoefficients,[1;2;-3],'AbsTol',2e-13);
            test.verifyEqual(math.NodalLeastSquaresCoefficients,[1;2;-3],'AbsTol',2e-13);
            test.verifyLessThan(math.SampleResidual,2e-13);
            test.verifyEqual(math.GaussianMass,1,'AbsTol',2e-15);
            test.verifyEqual(math.GaussianGram,eye(6),'AbsTol',2e-13);
            physics=ApplicationSolvers();
            test.verifyEqual(physics.PlasmaValues,repmat(physics.MaxwellianReference,3,1), ...
                'AbsTol',3e-11);
            test.verifyEqual(physics.PlasmaMass,2*pi,'AbsTol',3e-11);
            test.verifyEqual(physics.RadiationValues,ones(size(physics.RadiationValues)), ...
                'AbsTol',3e-11);
            test.verifyEqual(physics.RadiationMass,4*pi,'AbsTol',3e-11);
            test.verifyEqual(physics.AcceptedTimes,[0.002,0.002],'AbsTol',2e-15);
            test.verifyEqual(rng,originalRng);
            test.verifyEqual(findall(groot,'Type','figure'),figures);
            listing=dir(pwd); test.verifyEmpty(listing(~[listing.isdir]));
        end
    end
end
