classdef TestSpecularVelocityMap < matlab.unittest.TestCase
    methods (Test)
        function coordinateReflectionsAreCommutingInvolutions(test)
            V=[1,-1,1,-1;2,2,-2,-2];
            P=mdemat.common.geometry.reflectionPartners(V,weights=ones(4,1)/4);
            test.verifyEqual(P,[2,3;1,4;4,1;3,2]);
            for a=1:2
                reflected=V;reflected(a,:)=-reflected(a,:);
                test.verifyEqual(V(:,P(:,a)),reflected);
                test.verifyEqual(P(P(:,a),a),(1:4).');
            end
            test.verifyEqual(P(P(:,1),2),P(P(:,2),1));
        end

        function zeroAndVerySmallVelocitiesRemainDistinct(test)
            V=[-1e-200,0,1e-200];
            test.verifyEqual(mdemat.common.geometry.reflectionPartners(V),[3;2;1]);
            test.verifyEqual(mdemat.common.geometry.reflectionPartners([0,0;-2,2]),[1,2;2,1]);
            test.verifyEqual(mdemat.common.geometry.reflectionPartners(zeros(3,1)),ones(1,3));
        end

        function missingDuplicateAndNearlyClosedNodesAreRejected(test)
            test.verifyError(@()mdemat.common.geometry.reflectionPartners([1,2]), ...
                'mdemat:geometry:ReflectionClosure');
            test.verifyError(@()mdemat.common.geometry.reflectionPartners([-1,1,1]), ...
                'mdemat:geometry:ReflectionUnique');
            test.verifyError(@()mdemat.common.geometry.reflectionPartners([-1,1+eps]), ...
                'mdemat:geometry:ReflectionClosure');
            % Distinct nearby speeds are legitimate when their sign orbits
            % are exact. No tolerance merges the two physical components.
            test.verifyEqual(mdemat.common.geometry.reflectionPartners([-1,-(1+eps),1,1+eps]), ...
                [3;4;1;2]);
        end

        function velocityMeasureMustBePositiveAndReflectionInvariant(test)
            V=[-2,-1,0,1,2];w=[.3;.1;.2;.1;.3];
            test.verifyEqual(mdemat.common.geometry.reflectionPartners(V,weights=w),[5;4;3;2;1]);
            test.verifyError(@()mdemat.common.geometry.reflectionPartners(V,weights=[1;1;0;1;1]), ...
                'mdemat:geometry:ReflectionWeights');
            test.verifyError(@()mdemat.common.geometry.reflectionPartners(V,weights=ones(4,1)), ...
                'mdemat:geometry:ReflectionWeights');
            test.verifyError(@()mdemat.common.geometry.reflectionPartners(V,weights=[2;1;1;1;1]), ...
                'mdemat:geometry:ReflectionWeightSymmetry');
            test.verifyError(@()mdemat.common.geometry.reflectionPartners([-1,1],weights=[.5;.5+eps]), ...
                'mdemat:geometry:ReflectionWeightSymmetry');
        end
    end
end
