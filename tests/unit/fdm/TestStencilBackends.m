classdef TestStencilBackends < matlab.unittest.TestCase
    % Portable/automatic contracts remain executable without a compiler.
    methods (Test)
        function largeAutomaticActionMatchesTheIndependentSparseOperator(test)
            n=8192;
            boundary=struct('RowOffsets',[1;4;7],'ColumnIds',[1;2;3;n-2;n-1;n], ...
                'Weights',[1;-2;1;1;-2;1]);
            s=struct('Version',1,'SourceSize',n,'TargetSize',n,'DerivativeOrder',2, ...
                'Storage',"uniform",'Kernel',struct('InteriorRows',(2:n-1).', ...
                'Offsets',[-1;0;1],'Weights',[1;-2;1],'BoundaryRows',[1;n], ...
                'Boundary',boundary),'Certificate',struct());
            A=spdiags(repmat([1,-2,1],n,1),-1:1,n,n);
            A(1,:)=0;A(1,1:3)=[1,-2,1];A(n,:)=0;A(n,n-2:n)=[1,-2,1];
            U=reshape(sin(1:2*n),n,2)+1i*reshape(cos(1:2*n),n,2);
            test.verifyEqual(mdemat.common.fdm.applyStencil(s,U),A*U,AbsTol=2e-13);
        end

        function rectangularIndexedActionsHaveIndependentComplexMeaning(test)
            [s,A]=indexedStencil();U=reshape(sin(1:20),5,4)+1i*cos(reshape(1:20,5,4));
            W=reshape(cos(1:9),3,3)-2i;
            for backend=["matlab","auto"]
                test.verifyEqual(mdemat.common.fdm.applyStencil(s,U,backend=backend),A*U,AbsTol=2e-13);
                test.verifyEqual(mdemat.common.fdm.applyStencil(s,W,operation="transpose",backend=backend),A.'*W,AbsTol=2e-13);
                test.verifyEqual(mdemat.common.fdm.applyStencil(s,W,operation="adjoint",backend=backend),A'*W,AbsTol=2e-13);
            end
        end

        function oneTargetGhostStencilRetainsAColumnOfIncidences(test)
            s=mdemat.common.fdm.axisStencil(0,2,width=3,closure="ghost",ghostNodes=[-1;1]);
            A=[1,-2,1];U=[1;0;1];W=[3+2i,-1i];
            test.verifyEqual([s.SourceSize,s.TargetSize],[3,1]);
            for backend=["matlab","auto"]
                test.verifyEqual(mdemat.common.fdm.applyStencil(s,U,backend=backend),2,AbsTol=2e-15);
                test.verifyEqual(mdemat.common.fdm.applyStencil(s,W, ...
                    operation="transpose",backend=backend),A.'*W,AbsTol=2e-15);
                test.verifyEqual(mdemat.common.fdm.applyStencil(s,W, ...
                    operation="adjoint",backend=backend),A'*W,AbsTol=2e-15);
            end
        end

        function zeroUniformStencilAndEmptyRhsKeepTheirAxes(test)
            n=7;s=zeroStencil(n);U=reshape(sin(1:21),n,3)+1i;
            for backend=["matlab","auto"]
                for operation=["normal","transpose","adjoint"]
                    value=mdemat.common.fdm.applyStencil(s,U,operation=operation,backend=backend);
                    test.verifyEqual(value,zeros(n,3,'like',U));
                    value=mdemat.common.fdm.applyStencil(s,zeros(n,0),operation=operation,backend=backend);
                    test.verifySize(value,[n,0]);
                end
            end
            [s,~]=indexedStencil();
            test.verifySize(mdemat.common.fdm.applyStencil(s,zeros(5,0),backend="auto"),[3,0]);
            test.verifySize(mdemat.common.fdm.applyStencil(s,zeros(3,0),operation="adjoint",backend="auto"),[5,0]);
            % Only the empty boundary's single CSR offset is in the
            % original declared numeric-storage budget. An optional native
            % validation bitmap must not make automatic mode reject it.
            s=zeroStencil(32);
            test.verifySize(mdemat.common.fdm.applyStencil(s,zeros(32,0), ...
                backend="matlab",maxBytes=8),[32,0]);
            test.verifySize(mdemat.common.fdm.applyStencil(s,zeros(32,0), ...
                backend="auto",maxBytes=8),[32,0]);
        end

        function sparseAndSingleWeightInputsRetainPortableStorage(test)
            [s,~]=indexedStencil();U=sparse(reshape(sin(1:10),5,2)+1i);
            for firstWeight=[0,1]
                s.Kernel.Weights(1)=firstWeight;
                reference=mdemat.common.fdm.applyStencil(s,U,backend="matlab");
                actual=mdemat.common.fdm.applyStencil(s,U,backend="auto");
                test.verifyEqual(actual,reference);
                test.verifyEqual(issparse(actual),issparse(reference));
            end
            [s,~]=indexedStencil();s.Kernel.Weights=single(s.Kernel.Weights);U=full(U);
            reference=mdemat.common.fdm.applyStencil(s,U,backend="matlab");
            actual=mdemat.common.fdm.applyStencil(s,U,backend="auto");
            test.verifyEqual(actual,reference);test.verifyClass(actual,class(reference));
            if nativeAvailable()
                test.verifyError(@()mdemat.common.fdm.applyStencil(s,U,backend="native"), ...
                    'mdemat:fdm:NativeUnsupported');
            else
                test.verifyError(@()mdemat.common.fdm.applyStencil(s,U,backend="native"), ...
                    'mdemat:fdm:NativeUnavailable');
            end
        end

        function nativeRequestIsAnExplicitCapabilityContract(test)
            [s,A]=indexedStencil();U=reshape(1:10,5,2);
            if nativeAvailable()
                test.verifyEqual(mdemat.common.fdm.applyStencil(s,U,backend="native"),A*U,AbsTol=1e-13);
            else
                test.verifyError(@()mdemat.common.fdm.applyStencil(s,U,backend="native"), ...
                    'mdemat:fdm:NativeUnavailable');
            end
        end

        function portableMixedPrecisionUsesTheActualProductClass(test)
            base=[1,-2,1;0,1,0];
            kernel=struct('RowOffsets',[1;4;5],'ColumnIds',[1;2;3;2], ...
                'Weights',single([1;-2;1;1]));
            s=struct('Version',1,'SourceSize',3,'TargetSize',2,'DerivativeOrder',0, ...
                'Storage',"indexed",'Kernel',kernel,'Certificate',struct());
            for scale=[1,1+2i]
                s.Kernel.Weights=single(scale*[1;-2;1;1]);A=scale*base;
                for complexFields=[false,true]
                    U=[1,2;3,4;8,16];W=[1,2;3,5];
                    if complexFields,U=U+1i*[2,1;4,3;6,8];W=W+1i*[2,4;1,3];end
                    inputs={U,W,W};expected={single(A*U),single(A.'*W),single(A'*W)};
                    operations=["normal","transpose","adjoint"];
                    for backend=["matlab","auto"]
                        for k=1:3
                            value=mdemat.common.fdm.applyStencil(s,inputs{k}, ...
                                operation=operations(k),backend=backend);
                            test.verifyClass(value,'single');
                            test.verifyEqual(value,expected{k});
                        end
                        empty=mdemat.common.fdm.applyStencil(s,zeros(3,0),backend=backend);
                        test.verifyClass(empty,'single');test.verifySize(empty,[2,0]);
                    end
                end
            end
        end

        function portableIntegerScalarWeightsKeepTheirNativeArithmetic(test)
            kernel=struct('RowOffsets',[1;2],'ColumnIds',1,'Weights',uint8(3));
            s=struct('Version',1,'SourceSize',1,'TargetSize',1,'DerivativeOrder',0, ...
                'Storage',"indexed",'Kernel',kernel,'Certificate',struct());
            for backend=["matlab","auto"]
                for operation=["normal","transpose","adjoint"]
                    value=mdemat.common.fdm.applyStencil(s,[2,5], ...
                        operation=operation,backend=backend);
                    test.verifyClass(value,'uint8');test.verifyEqual(value,uint8([6,15]));
                end
            end
        end

        function mutableIndicesAndWeightsAreValidatedOnEveryCall(test)
            [s,~]=indexedStencil();U=ones(5,2);
            invalid={s,s,s,s,rmfield(s,'Certificate')};
            invalid{1}.Kernel.ColumnIds(2)=0;
            invalid{2}.Kernel.ColumnIds(2)=s.SourceSize+1;
            invalid{3}.Kernel.RowOffsets(3)=invalid{3}.Kernel.RowOffsets(2);
            invalid{4}.Kernel.Weights(1)=NaN;
            for backend=["matlab","auto"]
                for k=1:numel(invalid)
                    test.verifyError(@()mdemat.common.fdm.applyStencil(invalid{k},U,backend=backend), ...
                        'mdemat:fdm:InvalidStencil');
                end
                test.verifyError(@()mdemat.common.fdm.applyStencil(s,ones(4,2),backend=backend), ...
                    'mdemat:fdm:Shape');
                test.verifyError(@()mdemat.common.fdm.applyStencil(s,U,backend=backend,maxBytes=1), ...
                    'mdemat:fdm:Capacity');
            end
        end

        function invalidUniformPartitionAndOffsetsAreRejected(test)
            s=zeroStencil(5);s.Kernel.Offsets=0;s.Kernel.Weights=1;
            invalid={s,s,s};
            invalid{1}.Kernel.InteriorRows(2)=1;
            invalid{2}.Kernel.InteriorRows(2)=NaN;
            invalid{3}.Kernel.Offsets=1;
            for backend=["matlab","auto"]
                for k=1:numel(invalid)
                    test.verifyError(@()mdemat.common.fdm.applyStencil(invalid{k},ones(5,1),backend=backend), ...
                        'mdemat:fdm:InvalidStencil');
                end
            end
        end
    end
end

function [s,A]=indexedStencil()
kernel=struct('RowOffsets',[1;3;5;7],'ColumnIds',[1;3;3;3;2;5], ...
    'Weights',[1+2i;-1i;2;-.5;-2+1i;3]);
s=struct('Version',1,'SourceSize',5,'TargetSize',3,'DerivativeOrder',0, ...
    'Storage',"indexed",'Kernel',kernel,'Certificate',struct());
A=[1+2i,0,-1i,0,0;0,0,1.5,0,0;0,-2+1i,0,0,3];
end

function s=zeroStencil(n)
boundary=struct('RowOffsets',1,'ColumnIds',zeros(0,1),'Weights',zeros(0,1));
kernel=struct('InteriorRows',(1:n).','Offsets',zeros(0,1),'Weights',zeros(0,1), ...
    'BoundaryRows',zeros(0,1),'Boundary',boundary);
s=struct('Version',1,'SourceSize',n,'TargetSize',n,'DerivativeOrder',0, ...
    'Storage',"uniform",'Kernel',kernel,'Certificate',struct());
end

function yes=nativeAvailable()
folder=fileparts(which('mdemat.common.fdm.applyStencil'));
yes=exist(fullfile(folder,'private',['stencilApplyMex.',mexext]),'file')==3;
end
