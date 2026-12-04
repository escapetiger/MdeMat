classdef TestSymbolicStageMethods < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixturePath(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'unit','fixtures','methods')));
        end
    end
    methods (Test)
        function FourierGenerationAndCompilationKeepTheActualVariant(test)
            x=sym('x','real');basis=DerivedFourierGeneration(x,2,isNormalized=true);
            reference=mdemat.common.symbolic.FourierBasis(x,2,isNormalized=true);
            test.verifyEqual(basis.GenerationCalls,1);
            test.verifyEqual(basis.Expressions,-reference.Expressions);
            compiled=mdemat.common.symbolic.compileFunction(basis,1);
            test.verifyEqual(compiled.Handles{1,1}(.3),-1/sqrt(2*pi),AbsTol=1e-15);
            test.verifyEqual(compiled.Handles{2,2}(.3),sin(.3)/sqrt(pi),AbsTol=2e-15);
        end
        function LagrangeGenerationRetainsCardinality(test)
            x=sym('x','real');nodes=sym([-1,0,1]);basis=DerivedLagrangeGeneration(x,nodes);
            test.verifyEqual(basis.GenerationCalls,1);
            test.verifyEqual(subs(basis.Expressions,x,nodes),sym(eye(3)));
        end
        function SphericalGenerationKeepsTheExistingNormalizer(test)
            angles=sym('a',[2,1],'real');
            basis=DerivedSphericalGeneration(angles,1);
            reference=mdemat.common.symbolic.SphericalHarmonicBasis(angles,1);
            test.verifyEqual(basis.GenerationCalls,1);test.verifyEqual(basis.Expressions,reference.Expressions);
        end
    end
end
