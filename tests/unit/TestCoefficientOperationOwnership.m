classdef TestCoefficientOperationOwnership < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixtures(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')),'fixtures','methods')));
        end
    end
    methods (Test)
        function qrRejectsMutationAndInvalidResultsWithoutReplacingItsMatrix(test)
            q=CoefficientQrOwnershipProbe(eye(2));b=[1;2];
            for action=["replace","reset","reenter"]
                q.Action=action;test.verifyError(@()q.solve(b),'mdemat:linalg:LeastSquaresBusy');
                test.verifyEqual(q.Matrix,eye(2));test.verifyEqual(q.Factorizations,1);
            end
            for action=["invalid","shape"]
                q.Action=action;test.verifyError(@()q.solve(b),'mdemat:linalg:LeastSquaresResult');
            end
            q.Action="none";[x,r]=q.solve(b);test.verifyEqual(x,b);test.verifyEqual(r.ResidualNorm,0);
            q.setMatrix(2*eye(2));test.verifyEqual(q.solve(b),b/2);test.verifyEqual(q.Factorizations,2);
        end
        function spectralFactorIsPublishedOnlyAfterTheApplyStageSucceeds(test)
            basis=mdemat.data.function.Constant(1,1);s=CoefficientSpectralOwnershipProbe(basis,[],[],[],mass=1);
            for action=["replace","reenter"]
                s.Action=action;test.verifyError(@()s.solveMoments(1),'mdemat:spm:CoefficientBusy');test.verifyEqual(s.Mass,1);
            end
            s.Action="invalid";test.verifyError(@()s.solveMoments(1),'mdemat:spm:CoefficientResult');
            calls=s.FactorCalls;s.Action="none";test.verifyEqual(s.solveMoments(1),1);test.verifyEqual(s.FactorCalls,calls+1);
            test.verifyEqual(s.solveMoments(2),2);test.verifyEqual(s.FactorCalls,calls+1);
            s.Mass=2;test.verifyEqual(s.solveMoments(1),.5);
        end
        function angularFactorHasTheSameOwnerBoundaryWithoutACommonBase(test)
            ordinary=mdemat.custom.kinetic.angularSamples(1,4,reduction='symmetry');
            s=CoefficientAngularOwnershipProbe(ordinary.Basis,ordinary.Domain,ordinary.Projection,'symmetry');b=ones(s.NDofs,1);M=s.Mass;
            s.Action="replace";test.verifyError(@()s.solveMoments(b),'mdemat:kinetic:CoefficientBusy');test.verifyEqual(s.Mass,M);
            s.Action="invalid";test.verifyError(@()s.solveMoments(b),'mdemat:kinetic:CoefficientResult');
            calls=s.FactorCalls;s.Action="none";x=s.solveMoments(b);test.verifyEqual(s.FactorCalls,calls+1);
            test.verifyLessThan(norm(M*x-b),1e-12);
            test.verifyEqual(s.solveMoments(b),x);test.verifyEqual(s.FactorCalls,calls+1);
        end
        function anUncertifiedDerivedBasisCannotUseItsParentCoefficientFormula(test)
            basis=ScaledRecurrenceBasisProbe(3);info=basis.modeInfo();
            test.verifyFalse(info.MathematicsDeclared);test.verifyEmpty(info.Domain);test.verifyEmpty(info.IsNormalized);
            test.verifyError(@()mdemat.common.spm.derivativeMatrix(basis,1),'mdemat:spm:UnsupportedDerivative');
            space=ScaledRecurrenceSpaceProbe(3);x=[-.4,.1,.6];c=[1;2;3;4]+1i*[4;3;2;1];
            for order=1:3
                [d,target]=mdemat.common.spm.differentiateCoefficients(space,c,order);
                test.verifySameHandle(target,space);
                test.verifyEqual(target.eval(x,d),space.diff(x,c,order),AbsTol=4e-12);
            end
            [d,target]=mdemat.common.spm.differentiateCoefficients(space,c,0);test.verifyEqual(d,c);test.verifySameHandle(target,space);
        end
        function changedPhysicalHermiteTargetsKeepActualMethodParameters(test)
            s=DerivativeTargetSpaceProbe(3,1.4,17);x=[-.6,.2,.7];c=[1+1i;2;-1];
            [d,target]=mdemat.common.spm.differentiateCoefficients(s,c,1);
            test.verifyClass(target,'DerivativeTargetSpaceProbe');test.verifyEqual(target.Marker,17);test.verifyEqual(target.NDofs,4);
            test.verifyEqual(target.eval(x,d),s.diff(x,c,1),AbsTol=2e-13);
        end
        function interpolationParametersInvalidatePreparedMapsAndMutationsDoNotCommit(test)
            p=ParameterizedBarycentricProbe([-1,0,1]);samples=[1;0;1];query=[-.5;.5];p.prepare(query);
            test.verifyEqual(p.evaluate(samples),query.^2,AbsTol=1e-15);
            p.Scale=2;test.verifyError(@()p.evaluate(samples),'mdemat:interpolate:StaleMap');
            p.prepare(query);test.verifyEqual(p.evaluate(samples),2*query.^2,AbsTol=2e-15);
            p.ClearDuringRows=true;test.verifyError(@()p.prepare(query),'mdemat:interpolate:Busy');p.ClearDuringRows=false;
            test.verifyEqual(p.evaluate(samples),2*query.^2,AbsTol=2e-15);
            p.MutateDuringRows=true;test.verifyError(@()p.prepare(query),'mdemat:interpolate:MapChanged');p.MutateDuringRows=false;p.Scale=2;
            test.verifyEqual(p.evaluate(samples),2*query.^2,AbsTol=2e-15);
            p.clearMap();test.verifyError(@()p.evaluate(samples),'mdemat:interpolate:Unprepared');
        end
    end
end
