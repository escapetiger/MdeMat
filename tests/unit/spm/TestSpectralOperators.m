classdef TestSpectralOperators < matlab.unittest.TestCase
    % Independent analytic identities for the coefficient and sample APIs.
    methods (Test)
        function polynomialCoefficientDerivativesMatchAnalyticFamilies(test)
            for normalized=[false,true]
                families={mdemat.data.function.LegendreBasis(6,isNormalized=normalized), ...
                    mdemat.data.function.ChebyshevBasis(6,isNormalized=normalized), ...
                    mdemat.data.function.HermiteBasis(6,isNormalized=normalized)};
                points=[-0.9,-0.3,0,0.7,1];
                for i=1:numel(families)
                    basis=families{i};
                    for order=0:3
                        [D,target]=mdemat.common.spm.derivativeMatrix(basis,order);
                        test.verifyEqual(D.'*target.eval(points),basis.diff(points,order),AbsTol=3e-11);
                    end
                end
            end
        end
        function realFourierPairsUsePhysicalLengthAndComplexCoefficients(test)
            basis=mdemat.data.function.FourierBasis(2,lower=-1,upper=3,isNormalized=true);
            [D,target]=mdemat.common.spm.derivativeMatrix(basis,1);
            test.verifyEqual(full(D(2:3,2:3)),[0,pi/2;-pi/2,0],AbsTol=2e-15);
            C=[1+1i;2;-3i;0.7;0.2i]; points=[-0.7,0,1.1];
            test.verifyEqual((D*C).'*target.eval(points),C.'*basis.diff(points,1),AbsTol=8e-15);
        end
        function physicalHermiteDifferentiationReturnsTheExpandedTarget(test)
            source=mdemat.common.spm.hermiteSpace(1,4,temperature=0.7);
            C=[1;0.2i;-0.3;0.1]; points=[-0.8,0,0.3];
            [derivative,target]=mdemat.common.spm.differentiateCoefficients(source,C,2);
            test.verifyEqual(target.NDofs,6);
            test.verifyEqual(target.eval(points,derivative),source.diff(points,C,2),AbsTol=2e-14);
            basis=mdemat.data.function.MaxwellHermiteBasis(1,2,1e-300);
            test.verifyError(@() mdemat.common.spm.derivativeMatrix(basis,3),'mdemat:spm:DerivativeRange');
            test.verifyError(@() mdemat.common.spm.derivativeMatrix(mdemat.data.function.MaxwellHermiteBasis(2,2),[1,0]), ...
                'mdemat:spm:UnsupportedDerivative');
        end
        function squareSpectralCollocationDifferentiatesPolynomials(test)
            basis=mdemat.data.function.LegendreBasis(3);
            points=[-1,-0.2,0.3,1];
            D=mdemat.common.spm.collocationDerivative(basis,points,1);
            test.verifyEqual(D*(points.^3+2*points).', (3*points.^2+2).',AbsTol=3e-14);
            test.verifyError(@() mdemat.common.spm.collocationDerivative(basis,[-1,0,1],1),'mdemat:spm:CollocationShape');
            test.verifyError(@() mdemat.common.spm.collocationDerivative(basis,[0,0,0,1],1),'mdemat:spm:RankDeficient');
        end
        function projectionDistinguishesSamplesFromMoments(test)
            space=mdemat.common.spm.angularSpace(1,3,reduction='symmetry');
            nodes=space.Projection.Nodes;
            samples=(1+nodes+nodes.^2).';
            C=mdemat.common.spm.project(space,samples);
            test.verifyEqual(space.eval(nodes,C).',samples,AbsTol=5e-14);
            moments=(conj(space.Basis.eval(nodes)).*space.Projection.Weights)*samples;
            test.verifyEqual(space.solveMoments(moments),C,AbsTol=5e-14);
            test.verifyFalse(isprop(space,'Element'));
        end
        function nativeAngularDataHasItsOwnOwnerAndNoElement(test)
            native=mdemat.custom.kinetic.angularSamples(1,4,reduction='symmetry');
            test.verifyClass(native,'mdemat.custom.kinetic.AngularSampleSpace');
            test.verifyFalse(isprop(native,'Element'));
            data=mdemat.custom.kinetic.describeRepresentation(native);
            restored=mdemat.custom.kinetic.restoreRepresentation(data);
            test.verifyEqual(restored.Basis.eval(restored.Projection.Nodes),eye(native.NDofs),AbsTol=2e-14);
            test.verifyError(@() mdemat.common.spm.describeSpace(native),'mdemat:persistence:UnsupportedRepresentation');
        end
        function combinedWeightsAreTheEffectivePerModeScales(test)
            spectral=mdemat.common.spm.hermiteSpace(1,2);
            spaces={mdemat.custom.kinetic.WeightedSumSpace([],[]), ...
                mdemat.custom.kinetic.WeightedSumSpace(spectral,[]), ...
                mdemat.custom.kinetic.WeightedSumSpace([],spectral,rhsWeight=[0;2]), ...
                mdemat.custom.kinetic.WeightedSumSpace(spectral,spectral), ...
                mdemat.custom.kinetic.WeightedSumSpace(spectral,spectral,rhsWeight=[2;-3i])};
            expected={zeros(0,1),ones(2,1),[0;2],ones(4,1),[1;1;2;-3i]};
            for k=1:numel(spaces)
                test.verifyEqual(spaces{k}.Weights,expected{k});
                test.verifyNumElements(spaces{k}.Weights,spaces{k}.NDofs);
            end
            X=[-1,0,1]; C=[1;0.3i;2;-0.2];
            mixed=spaces{end}; actual=mixed.eval(X,C(1:2),C(3:4));
            scaled=mixed.Weights.*C;
            oracle=spectral.eval(X,scaled(1:2))+spectral.eval(X,scaled(3:4));
            test.verifyEqual(actual,oracle,AbsTol=2e-15);
        end
        function scaledKnownSampleDirectionAndEmptySummandsHaveExactMeaning(test)
            spectral=mdemat.common.spm.hermiteSpace(1,2);
            affine=mdemat.custom.kinetic.ScaledAffineSpace(spectral,[2;3;0.5]);
            C=[1;0.2i]; X=[-1,0,1]; direction=[0.1,0.2,0.3];
            Y=affine.eval(X,C,direction);
            test.verifyEqual(affine.direction(Y,X,C),direction,AbsTol=3e-16);
            sum=mdemat.custom.kinetic.WeightedSumSpace([],spectral);
            test.verifyEqual(sum.eval(X,[],C),spectral.eval(X,C));
            empty=mdemat.custom.kinetic.WeightedSumSpace([],[]);
            [left,right]=empty.split(zeros(0,3));
            test.verifySize(left,[0,3]); test.verifySize(right,[0,3]);
            test.verifySize(empty.combine(left,right),[0,3]);
        end
    end
end
