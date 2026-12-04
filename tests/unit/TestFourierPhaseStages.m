classdef TestFourierPhaseStages < matlab.unittest.TestCase
    methods (Test)
        function hugeIntegerPeriodsHaveFiniteExactValuesAndDerivatives(test)
            degree=16;points=[0,1e307,-1e307];
            basis=mdemat.data.function.FourierBasis(degree,lower=0,upper=1);
            expected=repmat([1;repmat([1;0],degree,1)],1,3);
            derivative=zeros(2*degree+1,3);
            derivative(3:2:end,:)=repmat(2*pi*(1:degree)',1,3);
            test.verifyEqual(basis.eval(points),expected,'AbsTol',4e-15);
            test.verifyTrue(isreal(basis.eval(points)));
            test.verifyEqual(basis.diff(points,1),derivative,'AbsTol',5e-13);
        end
        function reductionRetainsTheNonperiodicImaginaryCoordinate(test)
            degree=16;ordinate=.01;points=[1e307+1i*ordinate,-1e307-1i*ordinate];
            basis=mdemat.data.function.FourierBasis(degree,lower=0,upper=1);
            expected=zeros(2*degree+1,2);derivative=expected;expected(1,:)=1;
            for k=1:degree
                phase=2*pi*k*[1i*ordinate,-1i*ordinate];
                expected(2*k,:)=cos(phase);expected(2*k+1,:)=sin(phase);
                derivative(2*k,:)=-2*pi*k*sin(phase);
                derivative(2*k+1,:)=2*pi*k*cos(phase);
            end
            test.verifyEqual(basis.eval(points),expected,'AbsTol',2e-14);
            test.verifyEqual(basis.diff(points,1),derivative,'AbsTol',1e-12);
        end
        function representedNearEndpointAndInfiniteSpanContractsRemain(test)
            lower=2^40;span=2^-8;points=lower+span*(0:8)/8;
            basis=mdemat.data.function.FourierBasis(4,lower=lower,upper=lower+span);
            values=basis.eval(points);
            for k=1:4
                test.verifyEqual(values(2*k,:),cospi(k*(0:8)/4),'AbsTol',2e-15);
                test.verifyEqual(values(2*k+1,:),sinpi(k*(0:8)/4),'AbsTol',2e-15);
            end
            huge=mdemat.data.function.FourierBasis(4,lower=-realmax,upper=realmax);
            middle=huge.eval(0);
            test.verifyEqual(middle(2:2:end),(-1).^(1:4)','AbsTol',2e-15);
            test.verifyEqual(middle(3:2:end),zeros(4,1),'AbsTol',2e-15);
        end
        function derivedConcretePhaseDrivesEvaluationAndDifferentiation(test)
            degree=4;shift=.25;points=[0,.17,.625];
            basis=ShiftedFourierPhaseProbe(degree,shift,lower=0,upper=1);
            test.verifyEqual(basis.CoordinateCalls,0);
            actual=basis.eval(points);second=basis.diff(points,2);
            expected=zeros(size(actual));derivative=expected;expected(1,:)=1;
            for k=1:degree
                phase=k*(2*pi*points+pi*shift);
                expected(2*k,:)=cos(phase);expected(2*k+1,:)=sin(phase);
                derivative(2*k:2*k+1,:)=-(2*pi*k)^2*expected(2*k:2*k+1,:);
            end
            test.verifyEqual(actual,expected,'AbsTol',8e-15);
            test.verifyEqual(second,derivative,'AbsTol',3e-12);
            test.verifyEqual(basis.CoordinateCalls,2);
        end
    end
end
