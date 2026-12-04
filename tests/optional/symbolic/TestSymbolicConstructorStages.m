classdef TestSymbolicConstructorStages < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixtures(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'unit','fixtures','methods')));
        end
    end
    methods (Test)
        function polynomialLeafBuildsOnlyAfterItsPrivateParametersExist(test)
            x=sym('x','real');
            for normalized=[false,true]
                actual=DeferredPolynomialGenerationProbe(x,3,-2,lower=2,upper=5,isNormalized=normalized);
                reference=mdemat.common.symbolic.LegendreBasis(x,3,lower=2,upper=5,isNormalized=normalized);
                test.verifyEqual(actual.GenerationCalls,1);test.verifyEqual(actual.Expressions,-2*reference.Expressions);
                compiled=mdemat.common.symbolic.compileFunction(actual,1);
                test.verifyEqual(compiled.Handles{1,1}(3),double(subs(actual.Expressions(1),x,3)),AbsTol=2e-15);
            end
        end
        function everyBuiltinPolynomialConstructorStillCompletesItsDefinition(test)
            x=sym('x','real');
            families={mdemat.common.symbolic.LegendreBasis(x,3), ...
                mdemat.common.symbolic.ChebyshevBasis(x,3),mdemat.common.symbolic.HermiteBasis(x,3)};
            expected={ [sym(1);x;(3*x^2-1)/2;(5*x^3-3*x)/2], ...
                [sym(1);x;2*x^2-1;4*x^3-3*x], [sym(1);x;x^2-1;x^3-3*x] };
            for k=1:numel(families)
                test.verifyEqual(families{k}.NCodims,4);test.verifyEqual(expand(families{k}.Expressions-expected{k}),sym(zeros(4,1)));
            end
        end
    end
end
