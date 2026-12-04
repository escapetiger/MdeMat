classdef TestOdeStorageCache < matlab.unittest.TestCase
    methods (Test)
        function identicalEquationCanSwitchFromDenseToSparseFactors(test)
            method=mdemat.common.dae.structured.BeIntegrator(1);
            value=[1;0;0;-0.5];h=0.1;factor=1/(1+1.5*h);
            method.setTimeStep(dt=h);method.update(value);
            value=method.step(M=eye(3),L=-eye(3),P=[1;0;0],A=[1,0,0],B=2,C=0);
            test.verifyFalse(issparse(method.Solver.Lhs));
            test.verifyEqual(value,[factor;0;0;-factor/2],'AbsTol',3e-14);
            method.advance();method.setTimeStep(dt=h);method.update(value);
            value=method.step(M=speye(3),L=-speye(3),P=[1;0;0],A=[1,0,0],B=2,C=0);
            test.verifyEqual(value,[factor^2;0;0;-factor^2/2],'AbsTol',4e-14);
            test.verifyTrue(issparse(method.Solver.Lhs), ...
                'A newly declared sparse core must replace mathematically equal old dense storage.');
        end
    end
end
