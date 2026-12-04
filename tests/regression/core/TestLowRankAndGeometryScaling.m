classdef TestLowRankAndGeometryScaling < matlab.unittest.TestCase
    methods (Test)
        function momentCorrectionHasNoPhysicalUnitFloor(test)
            for scale=[1e-200,1e-20,1,1e200]
                initial=mdemat.data.lowrank.MatrixFactors(eye(2),scale*diag([1,.1]),eye(2));
                zero=initial.withFactors(eye(2),zeros(2),eye(2));
                [actual,report]=mdemat.common.lowrank.evolveAdaptive(initial,@(~,~)zero,[0,.1],.1, ...
                    leftMoment=ones(2,1),rightMoment=ones(2,1),preserveMoment=true, ...
                    MaxRank=1,RelativeTolerance=.2);
                target=1.1*scale;
                test.verifyEqual(sum(actual.materialize(),'all'),target,RelTol=3e-13);
                test.verifyGreaterThan(report.MomentCorrectionNorms(end),0);
                test.verifyTrue(report.AllMomentTolerancesMet);
                test.verifyLessThanOrEqual(abs(report.MomentDefects(end)),report.MomentTolerances(end));
                test.verifyEqual(report.CompressionDiscardedNorms(end),.1*scale,RelTol=3e-13);
                test.verifyFalse(report.TimeErrorEstimated);
            end
        end

        function complexMomentAndNonDiagonalMetricsRemainIndependent(test)
            left=[1;2i]; right=[1i;2];
            initial=mdemat.data.lowrank.MatrixFactors(eye(2),[1+2i,.2;0,.1-.05i],eye(2), ...
                LeftMetric=[3,.5;.5,1],RightMetric=[2,1i/3;-1i/3,1]);
            zero=initial.withFactors(eye(2),zeros(2),eye(2));
            target=left'*initial.materialize()*right;
            [actual,report]=mdemat.common.lowrank.evolveAdaptive(initial,@(~,~)zero,[0,.1],.1, ...
                leftMoment=left,rightMoment=right,preserveMoment=true,MaxRank=1,RelativeTolerance=.2);
            test.verifyEqual(left'*actual.materialize()*right,target,RelTol=5e-13);
            test.verifyTrue(report.AllMomentTolerancesMet);
            test.verifyTrue(isfinite(report.MomentTolerances(end)));
            test.verifyEqual(report.RepresentationChangeBounds, ...
                report.CompressionDiscardedNorms+report.MomentCorrectionNorms);
        end

        function momentCorrectionIsInvariantUnderFeasibleCovectorScalings(test)
            cases=[1e-200,1e200,1e-200;1,1e-150,1e-150;1,1e150,1e-150];
            for row=1:size(cases,1)
                fieldScale=cases(row,1);
                initial=mdemat.data.lowrank.MatrixFactors(eye(2),fieldScale*diag([1,.1]),eye(2));
                zero=initial.withFactors(eye(2),zeros(2),eye(2));
                left=cases(row,2)*ones(2,1); right=cases(row,3)*ones(2,1);
                [actual,report]=mdemat.common.lowrank.evolveAdaptive(initial,@(~,~)zero,[0,.1],.1, ...
                    leftMoment=left,rightMoment=right,preserveMoment=true, ...
                    MaxRank=1,RelativeTolerance=.2);
                test.verifyEqual(actual.materialize()/fieldScale,diag([1.1,0]),AbsTol=3e-13);
                test.verifyTrue(report.AllMomentTolerancesMet);
                test.verifyGreaterThan(report.MomentCorrectionNorms(end),0);
                % Compute this reference by a different association. The first
                % case would lose delta by dividing by ||left|| before ||right||.
                target=((left'*initial.materialize())*right);
                test.verifyEqual(report.TargetScalarMoments(end),target,RelTol=3e-13);
            end
        end

        function conservativeFlowDoesNotAccumulateSmallCompressionDefects(test)
            % Construct the conservative RHS densely in this test. Its
            % physical integral vanishes by the independent difference and
            % scattering identities, without applySeparated's compression.
            nx=12; velocity=[-1,-.4,.3,1]; weights=[.2;.4;.4;.2]; h=1/nx;
            x=((1:nx)'-.5)*h; left=h*ones(nx,1);
            initial=mdemat.data.lowrank.MatrixFactors([ones(nx,1),sin(2*pi*x)], ...
                diag([1,.1]),[ones(4,1),velocity'], ...
                LeftMetric=h*speye(nx),RightMetric=diag(weights));
            indices=(1:nx)';
            back=(eye(nx)-full(sparse(indices,mod(indices-2,nx)+1,1,nx,nx)))/h;
            forward=(full(sparse(indices,mod(indices,nx)+1,1,nx,nx))-eye(nx))/h;
            collision=weights*ones(1,4)/sum(weights)-eye(4);
            positive=diag(max(velocity,0)); negative=diag(min(velocity,0));
            stateMoments=[]; rhsMoments=[];
            [actual,report]=mdemat.common.lowrank.evolveAdaptive(initial,@conservative,[0,.2],.001, ...
                leftMoment=left,rightMoment=weights,preserveMoment=true, ...
                MaxRank=2,RelativeTolerance=1e-4);
            target=left'*initial.materialize()*weights;
            test.verifyEqual(left'*actual.materialize()*weights,target,AbsTol=2e-13);
            test.verifyLessThanOrEqual(max(abs(stateMoments-target)),2e-13);
            test.verifyLessThanOrEqual(max(abs(report.ScalarMoments-target)),2e-13);
            test.verifyLessThanOrEqual(max(abs(rhsMoments)),3e-13);
            test.verifyTrue(report.AllMomentTolerancesMet);
            test.verifyGreaterThan(nnz(report.MomentCorrectionNorms),0);
            function derivative=conservative(~,field)
                values=field.materialize();
                forcing=-back*values*positive-forward*values*negative+.7*values*collision;
                stateMoments(end+1)=left'*values*weights;
                rhsMoments(end+1)=left'*forcing*weights;
                derivative=field.withFactors(forcing,eye(4),eye(4));
            end
        end

        function nonzeroRhsMomentKeepsItsActualEulerIncrementOverManySteps(test)
            initial=mdemat.data.lowrank.MatrixFactors(eye(2),diag([1,.1]),eye(2));
            forcing=@(t,~)initial.withFactors(eye(2),(1+t)*diag([.03,.02]),eye(2));
            count=256; step=1/count;
            [actual,report]=mdemat.common.lowrank.evolveAdaptive(initial,forcing,[0,1],step, ...
                leftMoment=ones(2,1),rightMoment=ones(2,1),preserveMoment=true, ...
                MaxRank=1,RelativeTolerance=.2);
            % Sum the affine-in-time RHS by an independent arithmetic-series
            % formula, not by the solver's factor contractions or histories.
            expected=1.1+.05*(count*step+step^2*count*(count-1)/2);
            test.verifyEqual(sum(actual.materialize(),'all'),expected,AbsTol=2e-13);
            test.verifyEqual(report.TargetScalarMoments(end),expected,AbsTol=2e-13);
            test.verifyTrue(report.AllMomentTolerancesMet);
            test.verifyEqual(report.Steps,count);
        end

        function zeroMomentAndCompressionCertificateHaveDifferentScopes(test)
            initial=mdemat.data.lowrank.MatrixFactors(eye(2),diag([1,-.1]),eye(2));
            zero=initial.withFactors(eye(2),zeros(2),eye(2));
            [actual,report]=mdemat.common.lowrank.evolveAdaptive(initial,@(~,~)zero,[0,.1],.1, ...
                leftMoment=ones(2,1),rightMoment=[.1;1],preserveMoment=true, ...
                MaxRank=1,RelativeTolerance=.2);
            test.verifyEqual(ones(1,2)*actual.materialize()*[.1;1],0,AbsTol=2e-14);
            test.verifyTrue(report.AllMomentTolerancesMet);
            test.verifyTrue(report.AllCompressionTolerancesMet);
            test.verifyGreaterThan(report.MomentCorrectionNorms(end),.9);
            test.verifyGreaterThan(report.RepresentationChangeBounds(end),.9);
        end

        function lostMomentSubspaceIsAnExplicitFailure(test)
            initial=mdemat.data.lowrank.MatrixFactors(eye(2),diag([1,.1]),eye(2));
            zero=initial.withFactors(eye(2),zeros(2),eye(2));
            test.verifyError(@()mdemat.common.lowrank.evolveAdaptive(initial,@(~,~)zero,[0,.1],.1, ...
                leftMoment=[0;1],rightMoment=[0;1],preserveMoment=true,MaxRank=1), ...
                'mdemat:ode:MassSubspaceLost');
        end

        function aZeroCoreDoesNotEvaluateAnOverflowingCovectorContraction(test)
            initial=mdemat.data.lowrank.MatrixFactors([realmax;realmax],0,[1;0]);
            [actual,report]=mdemat.common.lowrank.evolveAdaptive(initial,@(~,x)x,[0,.1],.1, ...
                leftMoment=ones(2,1),rightMoment=ones(2,1),preserveMoment=true);
            test.verifyEqual(actual.materialize(),zeros(2));
            test.verifyEqual(report.ScalarMoments,[0,0]);
            test.verifyTrue(report.AllMomentTolerancesMet);
        end

        function eulerCompressionMatchesIndependentWeightedBestRank(test)
            mx=diag([1,2,3]); mv=diag([4,3,2,1]);
            first=mdemat.data.lowrank.MatrixFactors([1,0;0,1;1,-1],diag([1,.2]), ...
                [1,0;0,1;1,1;2,-1],LeftMetric=mx,RightMetric=mv);
            forcing=mdemat.data.lowrank.MatrixFactors([1;2;-1],.3,[1;-1;0;1], ...
                LeftMetric=mx,RightMetric=mv);
            h=.2; raw=first.materialize()+h*forcing.materialize();
            cx=chol(mx); cv=chol(mv);
            [u,s,v]=svd(cx*raw*cv','econ');
            reference=cx\(u(:,1)*s(1,1)*v(:,1)')/cv';
            [actual,report]=mdemat.common.lowrank.evolveAdaptive(first,@(~,~)forcing,[0,h],h, ...
                RelativeTolerance=0,MaxRank=1);
            test.verifyEqual(actual.materialize(),reference,AbsTol=2e-13);
            test.verifyEqual(report.CompressionDiscardedNorms(end),norm(diag(s(2:end,2:end))),RelTol=4e-13);
            test.verifyTrue(report.AnyRankLimitReached);
        end

        function aRemoteBatchMemberCannotChangeALocalIntersection(test)
            [single,flag]=mdemat.common.geometry.intersectSegmentPlane([0;0],[2;0],[1;0],-1);
            [batch,flags]=mdemat.common.geometry.intersectSegmentPlane( ...
                [0,1e16;0,0],[2,1e16+2;0,0],[1;0],-1);
            test.verifyTrue(flag);
            test.verifyEqual(single,[1;0]);
            test.verifyEqual(flags,[true,false]);
            test.verifyEqual(batch,single);
            [point,flag]=mdemat.common.geometry.intersectSegmentPlane( ...
                sparse([0;0]),sparse([2;0]),sparse([1;0]),sparse(-1));
            test.verifyTrue(flag); test.verifyEqual(point,[1;0]);
        end

        function pairedPlanesRetainPhysicalToleranceAndScaling(test)
            first=zeros(2,2); last=[2,0;0,4]; normal=eye(2); offset=[-1,-2];
            [value,flags]=mdemat.common.geometry.intersectSegmentPlane(first,last,normal,offset);
            test.verifyEqual(value,[1,0;0,2]); test.verifyTrue(all(flags));
            scales=[1e-200,-1e200];
            [scaled,scaledFlags]=mdemat.common.geometry.intersectSegmentPlane( ...
                first,last,normal.*scales,offset.*scales);
            test.verifyEqual(scaled,value,AbsTol=4e-15);
            test.verifyEqual(scaledFlags,flags);
        end

        function singleCoordinatesKeepTheirPrecisionAndLocalBatchScale(test)
            first=single([0;0]); last=single([2;0]);
            % The plane lies outside the endpoint by four single ulps.
            % It is within the single default distance, but not the double one.
            offset=-2-4*double(eps(single(2)));
            [point,flag]=mdemat.common.geometry.intersectSegmentPlane(first,last,[1;0],offset);
            test.verifyTrue(flag); test.verifyClass(point,'single');
            test.verifyEqual(point,last);
            [batch,flags]=mdemat.common.geometry.intersectSegmentPlane( ...
                [first,single([1e7;0])],[last,single([1e7+2;0])],[1;0],offset);
            test.verifyEqual(flags,[true,false]); test.verifyEqual(batch,point);
            [empty,flags]=mdemat.common.geometry.intersectSegmentPlane( ...
                zeros(2,0,'single'),zeros(2,0,'single'),[1;0],0);
            test.verifyClass(empty,'single'); test.verifyEmpty(empty);
            test.verifyEqual(flags,false(1,0));
        end

        function tinyCoordinatesAreResolvedWithoutAUnitDistanceFloor(test)
            first=zeros(2,1,'single'); last=single([2e-30;0]);
            midpoint=double(last(1))/2;
            [point,flag]=mdemat.common.geometry.intersectSegmentPlane(first,last,[1;0],-midpoint);
            test.verifyTrue(flag); test.verifyClass(point,'single');
            test.verifyEqual(point,single([midpoint;0]));
            [point,flag]=mdemat.common.geometry.intersectSegmentPlane([0;0],[2e-300;0],[1;0],-1e-300);
            test.verifyTrue(flag); test.verifyEqual(point,[1e-300;0],RelTol=2e-15);
            extent=realmax('single');
            [point,flag]=mdemat.common.geometry.intersectSegmentPlane( ...
                [-extent;single(0)],[extent;single(0)],[1;0],0);
            test.verifyTrue(flag); test.verifyEqual(point,zeros(2,1,'single'));
        end

        function oppositeExtremeEndpointsHaveAFiniteIntersection(test)
            [point,flag]=mdemat.common.geometry.intersectSegmentPlane( ...
                [-realmax;0],[realmax;0],[1;0],0,tol=.1);
            test.verifyTrue(flag); test.verifyEqual(point,[0;0]);
            [point,flag]=mdemat.common.geometry.intersectSegmentPlane( ...
                [0;0],[realmax;realmax],[.5;.5],-realmax,tol=1e-8);
            test.verifyTrue(flag); test.verifyEqual(point,[realmax;realmax]);
        end

        function anUnrelatedHugeCoordinateDoesNotEraseAResolvedAxis(test)
            [point,flag]=mdemat.common.geometry.intersectSegmentPlane( ...
                [realmax;0],[realmax;2],[0;1],-1,tol=1e-12);
            test.verifyTrue(flag); test.verifyEqual(point,[realmax;1]);
        end

        function nonuniqueEmptyAndPointCasesKeepTheirMeaning(test)
            [point,flag]=mdemat.common.geometry.intersectSegmentPlane([0;0],[1;0],[0;1],0);
            test.verifyFalse(flag); test.verifyEmpty(point);
            [point,flag]=mdemat.common.geometry.intersectSegmentPlane([1;2],[1;2],[1;0],-1);
            test.verifyTrue(flag); test.verifyEqual(point,[1;2]);
            [point,flag]=mdemat.common.geometry.intersectSegmentPlane(zeros(2,0),zeros(2,0),[1;0],0);
            test.verifyEmpty(point); test.verifyEqual(flag,false(1,0));
        end

        function unresolvedPlaneArithmeticHasAnExplicitDiagnostic(test)
            point=[1e308;-1e308;1e-308]; normal=1e-308*ones(3,1);
            test.verifyError(@()mdemat.common.geometry.intersectSegmentPlane( ...
                point,point,normal,0,tol=1e-320),'mdemat:geometry:UnresolvedPlaneResidual');
        end

        function polytopeClassificationStreamsAllFacetsWithoutChangingAxes(test)
            poly=mdemat.data.geometry.Polytope([0,1,1,0;0,0,1,1], ...
                {[1,2],[2,3],[3,4],[4,1]});
            points=reshape([.2,0,1.5,.9;.4,.3,.5,.7],2,2,2);
            [inside,boundary,outside]=mdemat.common.geometry.classifyPolytope(poly,points);
            test.verifyEqual(inside,reshape([true,false,false,true],1,2,2));
            test.verifyEqual(boundary,reshape([false,true,false,false],1,2,2));
            test.verifyEqual(outside,reshape([false,false,true,false],1,2,2));
        end
    end
end
