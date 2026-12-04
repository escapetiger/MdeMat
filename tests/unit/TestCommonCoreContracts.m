classdef TestCommonCoreContracts < matlab.unittest.TestCase
    methods (Test)
        function compressionCertificatesSurviveMeaningfulRescaling(test)
            for scale=[1e-200,1e200]
                [exact,a]=mdemat.common.lowrank.compress(eye(2),diag(scale*[1,.5]),eye(2),RelativeTolerance=0);
                test.verifyEqual(exact.Rank,2);test.verifyEqual(a.DiscardedNorm,0);test.verifyTrue(a.ToleranceMet);
                [reduced,b]=mdemat.common.lowrank.compress(eye(2),diag(scale*[1,.5]),eye(2),RelativeTolerance=.6,MaxRank=1);
                difference=diag([1,.5])-reduced.materialize()/scale;
                test.verifyEqual(norm(difference,'fro')/norm([1,.5]),b.RelativeDiscardedNorm,AbsTol=1e-14);
                test.verifyEqual(b.DiscardedNorm/scale,.5,AbsTol=1e-14);test.verifyTrue(b.ToleranceMet);
            end
        end
        function compressionUsesSafeColumnGaugesAndFiniteCoreAssociations(test)
            for factors={[1e200,1e200,1e-200],[1e-200,1e200,1e200], ...
                    [1e-200,1e-200,1e200],[1e200,1e-200,1e-200]}
                values=factors{1};
                [field,report]=mdemat.common.lowrank.compress(values(1),values(2),values(3),RelativeTolerance=0);
                if values(2)==1e200,expected=1e200;else,expected=1e-200;end
                test.verifyEqual(field.materialize()/expected,1,AbsTol=5e-15);
                test.verifyEqual(report.InputNorm/expected,1,AbsTol=5e-15);
                test.verifyEqual(report.DiscardedNorm,0);test.verifyTrue(report.ToleranceMet);
            end
            [field,report]=mdemat.common.lowrank.compress(diag([1e200,1e-200]), ...
                diag([1e-200,1e200]),eye(2),RelativeTolerance=0);
            test.verifyEqual(field.materialize(),eye(2),AbsTol=4e-15);
            test.verifyEqual(field.Rank,2);test.verifyEqual(report.DiscardedNorm,0);
            complexField=mdemat.common.lowrank.compress(1i*1e200,1e200,1i*1e-200,RelativeTolerance=0);
            test.verifyEqual(complexField.materialize()/1e200,1,AbsTol=5e-15);
        end
        function weightedFactorizationHasAnExplicitRepresentabilityBoundary(test)
            [field,report]=mdemat.common.lowrank.compress(1e200,1e-200,1, ...
                LeftMetric=1e308,RelativeTolerance=0);
            test.verifyEqual(field.materialize(),1,AbsTol=4e-15);
            test.verifyEqual(report.InputNorm/1e154,1,AbsTol=4e-15);
            test.verifyEqual(field.U'*1e308*field.U,1,AbsTol=4e-15);
            test.verifyError(@()mdemat.common.linalg.weightedQr(1e200,1e308), ...
                'mdemat:lowrank:UnrepresentableFactorization');
            test.verifyError(@()mdemat.common.linalg.weightedQr(1e-200,1e-308), ...
                'mdemat:lowrank:UnrepresentableFactorization');
            test.verifyError(@()mdemat.common.lowrank.compress(1,realmax,4), ...
                'mdemat:lowrank:UnrepresentableCore');
        end
        function logicalTensorAxesRoundtripIncludingEmptyModes(test)
            for shape={[2,3,4],[2,0,3],[1,3,1]}
                n=shape{1};tensor=reshape(1:prod(n),n);
                for mode=1:numel(n)
                    matrix=mdemat.utils.array.unfold(tensor,n,mode);
                    test.verifyEqual(size(matrix),[n(mode),prod(n([1:mode-1,mode+1:end]))]);
                    test.verifyEqual(mdemat.utils.array.fold(matrix,n,mode),tensor);
                end
            end
            test.verifyError(@()mdemat.utils.array.unfold(ones(2,3),[3,2],1),'mdemat:linalg:TensorShape');
            test.verifyEqual(size(mdemat.utils.array.khatrirao(zeros(2,0),zeros(3,0))),[6,0]);
        end
        function sparseLogicalSingletonModesUseOnlyMatrixViews(test)
            original=sparse([1,2],[1,3],[2+3i,-4],2,3);
            for mode=1:4
                if mode==1,expected=original;
                elseif mode==2,expected=original.';
                else,expected=reshape(original,1,6);end
                matrix=mdemat.utils.array.unfold(original,[2,3,1,1],mode);
                restored=mdemat.utils.array.fold(matrix,[2,3,1,1],mode);
                test.verifyTrue(issparse(matrix));test.verifyTrue(issparse(restored));
                test.verifyEqual(matrix,expected);test.verifyEqual(restored,original);
            end
            empty=sparse(2,0);
            matrix=mdemat.utils.array.unfold(empty,[2,0,1],3);
            test.verifyEqual(size(matrix),[1,0]);test.verifyTrue(issparse(matrix));
            test.verifyEqual(mdemat.utils.array.fold(matrix,[2,0,1],3),empty);
            packed=sparse(reshape(1:8,2,4));
            test.verifyError(@()mdemat.utils.array.fold(packed,[2,2,2],1), ...
                'mdemat:linalg:SparseTensorShape');
            test.verifyEqual(mdemat.utils.array.fold(full(packed),[2,2,2],1),reshape(1:8,2,2,2));
        end
        function legacyCutRetainsSqueezeShapeAndColumnMajorSliceOrder(test)
            % Independent numeric oracles specify the legacy output shape;
            % no inverse fold/unfold call is used to manufacture expectations.
            logicalTensor=reshape(logical([1,0,0,1,1,0]),[2,1,3]);
            first=mdemat.utils.array.cut(logicalTensor,1);
            test.verifyEqual(size(first),[2,1]);
            test.verifyEqual(first{1},[true;false;true]);
            test.verifyEqual(first{2},[false;true;false]);
            singleton=mdemat.utils.array.cut(logicalTensor,2);
            test.verifyEqual(singleton,{[true,false,true;false,true,false]});
            test.verifyEqual(mdemat.utils.array.cut(zeros(2,0,3),1),{});
            test.verifyEqual(mdemat.utils.array.cut(zeros(2,0,3),2),{});
            row=reshape(logical([1,0,1,0,1,0]),[1,3,1,2]);
            slices=mdemat.utils.array.cut(row,4);
            test.verifyEqual(slices{1},[true,false,true]);
            test.verifyEqual(slices{2},[false,true,false]);
            complexTensor=reshape(1:12,[2,3,2])+1i*reshape(21:32,[2,3,2]);
            actual=mdemat.utils.array.cut(complexTensor,2);
            expected={complex([1,7;2,8],[21,27;22,28]); ...
                complex([3,9;4,10],[23,29;24,30]); ...
                complex([5,11;6,12],[25,31;26,32])};
            test.verifyEqual(actual,expected);
        end
        function sparsePruningTouchesStoredValuesAndPreservesDiagnostics(test)
            A=sparse([1,2,3],[1,2,3],[NaN,1e-200,2],3,3);
            B=mdemat.utils.array.zeroing(A,1e-100);
            test.verifyTrue(issparse(B));test.verifyTrue(isnan(B(1,1)));
            test.verifyEqual(full(B(2,2)),0);test.verifyEqual(full(B(3,3)),2);
            test.verifyEqual(mdemat.utils.array.zeroing(sparse(1e-200),0),sparse(1e-200));
        end
        function segmentDistanceToleranceIsSymmetric(test)
            a=[-1;0;0];b=[1;0;0];c=[0;-1e10;1e-6];d=[0;1e10;1e-6];
            [~,first]=mdemat.common.geometry.intersectSegments(a,b,c,d);
            [~,second]=mdemat.common.geometry.intersectSegments(c,d,a,b);
            test.verifyEqual(first,second);
            [~,strict]=mdemat.common.geometry.intersectSegments(a,b,c,d,tol=1e-9);
            test.verifyFalse(strict);
            % An unrelated large pair cannot make a small skew pair intersect.
            p1=[-1;0;0];p2=[1;0;0];p3=[0;-1;1e-8];p4=[0;1;1e-8];
            [~,alone]=mdemat.common.geometry.intersectSegments(p1,p2,p3,p4);
            [~,batch]=mdemat.common.geometry.intersectSegments( ...
                [p1,a],[p2,b],[p3,c],[p4,d]);
            test.verifyFalse(alone);test.verifyEqual(batch(1),alone);
            center=pow2(1023);radius=pow2(1020);
            [point,found]=mdemat.common.geometry.intersectSegments( ...
                [center;-1],[center;1],[center-radius;0],[center+radius;0],tol=.1);
            test.verifyTrue(found);test.verifyEqual(point,[center;0]);
            test.verifyError(@()mdemat.common.geometry.intersectSegments( ...
                [-realmax;0],[realmax;0],[0;-1],[0;1]), ...
                'mdemat:geometry:UnrepresentableSegments');
        end
        function mixedSparseDenseBlocksUseTheDeclaredOutputStrategy(test)
            A=mdemat.common.linalg.block({sparse([1,2]),[3,4]},1,[2,2]);
            test.verifyFalse(issparse(A));test.verifyEqual(A,[1,2,3,4]);
        end
        function periodicCandidateIndexPreservesExactRelations(test)
            mesh=mdemat.data.mesh.Triangulation([0,0;1,0;1,1;0,1],[1,2,3;1,3,4]);
            record=mdemat.common.geometry.matchPeriodicFaces(mesh,[0,1,0,1]);
            test.verifyEqual(record.FaceMap,record.FaceMap.');
            test.verifyEqual(nnz(record.FaceMap),4);
            mesh.setPeriodicity(record);
            test.verifyEqual(mesh.FaceToFaceTable,record.FaceMap);
            % Geometric boundary identity is independent of periodic pairing.
            test.verifyNumElements(mesh.Boundary,4);
        end
        function finiteDifferenceRejectsUnrepresentableAndUnboundedInputs(test)
            test.verifyError(@()mdemat.common.fdm.secondDerivative(1e7,[0,1]),'mdemat:fdm:Capacity');
            test.verifyError(@()mdemat.common.fdm.secondDerivative(10,[1e16,1e16+2]),'mdemat:fdm:UnrepresentableGrid');
            test.verifyError(@()mdemat.common.fdm.secondDerivative(1,[-1e-154,1e-154]),'mdemat:fdm:UnrepresentableGrid');
            [L,x,lift]=mdemat.common.fdm.secondDerivative(7,[0,1]);
            u=x.*(1-x);
            test.verifyEqual(L*u+lift*[0;0],-2*ones(7,1),AbsTol=1e-13);
        end
    end
end
