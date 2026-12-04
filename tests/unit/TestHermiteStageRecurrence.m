classdef TestHermiteStageRecurrence < matlab.unittest.TestCase
    methods (Test)
        function recurrenceMatchesFullCoupledTriangularEquation(test)
            matrix=[2,1i;-1,3];rates=sqrt(1:3);factor=.17;
            base=reshape(1:8,2,4)/8;equilibrium=[.5,0,0,0;-.25,0,0,0];
            operator=kron(sparse(2:4,1:3,rates,4,4),matrix);
            A=speye(8)-factor*operator;b=base(:)-factor*operator*equilibrium(:);
            residual=@(value) A*value-b;
            equation=struct('Mass',speye(8),'Base',base(:),'Factor',factor);
            method=mdemat.application.plasma.HermiteForceStageSolver(matrix,rates,equilibrium);
            [actual,report]=method.solve(residual,base(:),equation);
            test.verifyEqual(actual,A\b,AbsTol=5e-14);
            test.verifyLessThan(report.fNorm,5e-14);
            test.verifyEqual(actual(1:2),base(:,1));
        end
        function closedStageRejectsAnIncompatibleMass(test)
            method=mdemat.application.plasma.HermiteForceStageSolver(1,1,[0,0]);
            equation=struct('Mass',2*speye(2),'Base',[1;0],'Factor',.1);
            test.verifyError(@()method.solve(@(x)x,[1;0],equation),'mdemat:plasma:ForceStageMass');
        end
    end
end
