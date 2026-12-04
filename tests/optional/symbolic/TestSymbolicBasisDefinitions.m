classdef TestSymbolicBasisDefinitions < matlab.unittest.TestCase
    methods (TestClassSetup)
        function requireSymbolic(test)
            test.assertTrue(logical(license('test','Symbolic_Toolbox')), ...
                'This dedicated suite requires Symbolic Math Toolbox.');
        end
    end
    methods (Test)
        function lagrangeBudgetPrecedesPolynomialConstruction(test)
            x=sym('x','real'); nodes=sym([-1,0,1]);
            test.verifyError(@()mdemat.common.symbolic.LagrangeBasis(x,nodes,maxModes=2), ...
                'mdemat:symbolic:GenerationBudget');
            basis=mdemat.common.symbolic.LagrangeBasis(x,nodes,maxModes=3);
            expected=[x*(x-1)/2;1-x^2;x*(x+1)/2];
            test.verifyTrue(all(isAlways(simplify(basis.Expressions-expected)==0)));
            test.verifyEqual(size(basis.Expressions),[3,1]);
            test.verifyEqual(basis.DefinitionIdentity.OwnerClass,'mdemat.common.symbolic.LagrangeBasis');
            compiled=mdemat.common.symbolic.compileFunction(basis,1);
            identity=eye(3);
            for row=1:3
                test.verifyEqual(compiled.Handles{row,1}(double(nodes)),identity(row,:));
            end
        end

        function generatedFourierExpressionsRetainTheirDefinition(test)
            x=sym('x','real');
            basis=mdemat.common.symbolic.FourierBasis(x,2,lower=-1,upper=3,isNormalized=true);
            phase=sym(pi)*(x+1)/2;
            expected=[sym(1)/2;cos(phase)/sqrt(sym(2));sin(phase)/sqrt(sym(2)); ...
                cos(2*phase)/sqrt(sym(2));sin(2*phase)/sqrt(sym(2))];
            test.verifyTrue(all(isAlways(simplify(basis.Expressions-expected)==0)));
            test.verifyEqual(basis.DefinitionIdentity.ExpressionText, ...
                arrayfun(@char,basis.Expressions,UniformOutput=false));
        end
    end
end
