classdef TestStencilMex < matlab.unittest.TestCase
    % Explicit capability job: compilation is required, never assumed/skipped.
    methods (TestClassSetup)
        function requireCompiledKernel(test)
            folder=fileparts(which('mdemat.common.fdm.applyStencil'));
            test.assertEqual(exist(fullfile(folder,'private',['stencilApplyMex.',mexext]),'file'),3, ...
                'Build the optional kernel with buildNativeKernels before running tests/native.');
        end
    end
    methods (Test)
        function largeAutomaticUnsupportedRangesRetainPortableArithmetic(test)
            n=8192;
            kernel=struct('RowOffsets',(1:n+1).','ColumnIds',(1:n).', ...
                'Weights',1e-200*ones(n,1));
            s=struct('Version',1,'SourceSize',n,'TargetSize',n,'DerivativeOrder',0, ...
                'Storage',"indexed",'Kernel',kernel,'Certificate',struct());
            U=1e-120*ones(n,2);
            portable=mdemat.common.fdm.applyStencil(s,U,backend="matlab");
            test.verifyGreaterThan(min(portable,[],'all'),0);
            test.verifyEqual(mdemat.common.fdm.applyStencil(s,U),portable);
            test.verifyError(@()mdemat.common.fdm.applyStencil(s,U,backend="native"), ...
                'mdemat:fdm:NativeUnsupported');
        end

        function uniformAndIndexedComplexActionsMatchLiteralMatrices(test)
            [indexed,A]=indexedStencil();[uniform,B]=uniformStencil();
            stencils={indexed,uniform};matrices={A,B};
            for k=1:2
                s=stencils{k};matrix=matrices{k};
                X=reshape(sin(1:s.SourceSize*4),s.SourceSize,4)+1i*cos(reshape(1:s.SourceSize*4,s.SourceSize,4));
                Y=reshape(cos(1:s.TargetSize*3),s.TargetSize,3)-.3i;
                operations=["normal","transpose","adjoint"];
                inputs={X,Y,Y};expected={matrix*X,matrix.'*Y,matrix'*Y};
                for operation=1:3
                    actual=mdemat.common.fdm.applyStencil(s,inputs{operation}, ...
                        operation=operations(operation),backend="native");
                    reference=mdemat.common.fdm.applyStencil(s,inputs{operation}, ...
                        operation=operations(operation),backend="matlab");
                    test.verifyEqual(actual,expected{operation},AbsTol=2e-13);
                    test.verifyEqual(actual,reference,AbsTol=2e-13);
                end
            end
        end

        function rectangularGhostOperatorsRetainAdjointPairing(test)
            s=mdemat.common.fdm.axisStencil((0:4).',1,width=3,closure="ghost",ghostNodes=[-1;5]);
            s.Kernel.Weights=s.Kernel.Weights*(1+2i);
            X=reshape(sin(1:21),7,3)+1i;Y=reshape(cos(1:15),5,3)-2i;
            A=mdemat.common.fdm.stencilMatrix(s);
            forward=mdemat.common.fdm.applyStencil(s,X,backend="native");
            adjoint=mdemat.common.fdm.applyStencil(s,Y,operation="adjoint",backend="native");
            test.verifyEqual(forward,A*X,AbsTol=2e-13);
            test.verifyEqual(adjoint,A'*Y,AbsTol=2e-13);
            test.verifyEqual(sum(conj(Y).*forward,'all'),sum(conj(adjoint).*X,'all'),AbsTol=2e-12);
        end

        function zeroWeightsAndEmptyFieldsNeedNoIndexedAccess(test)
            n=9;boundary=struct('RowOffsets',1,'ColumnIds',zeros(0,1),'Weights',zeros(0,1));
            s=struct('Version',1,'SourceSize',n,'TargetSize',n,'DerivativeOrder',0, ...
                'Storage',"uniform",'Kernel',struct('InteriorRows',(1:n).','Offsets',zeros(0,1), ...
                'Weights',zeros(0,1),'BoundaryRows',zeros(0,1),'Boundary',boundary),'Certificate',struct());
            for operation=["normal","transpose","adjoint"]
                input=ones(n,3)+1i;
                test.verifyEqual(mdemat.common.fdm.applyStencil(s,input, ...
                    operation=operation,backend="native"),zeros(n,3,'like',input));
                test.verifySize(mdemat.common.fdm.applyStencil(s,zeros(n,0), ...
                    operation=operation,backend="native"),[n,0]);
            end
        end

        function extremeRangeUsesPortableArithmeticWithoutHidingItsResult(test)
            kernel=struct('RowOffsets',[1;2;3],'ColumnIds',[1;2],'Weights',[1e-200;1e-200]);
            s=struct('Version',1,'SourceSize',2,'TargetSize',2,'DerivativeOrder',0, ...
                'Storage',"indexed",'Kernel',kernel,'Certificate',struct());
            U=[1e-120,2e-120;3e-120,4e-120];
            test.verifyError(@()mdemat.common.fdm.applyStencil(s,U,backend="native"), ...
                'mdemat:fdm:NativeUnsupported');
            portable=mdemat.common.fdm.applyStencil(s,U,backend="matlab");
            test.verifyEqual(mdemat.common.fdm.applyStencil(s,U,backend="auto"),portable);
            test.verifyEqual(portable,1e-200*U);
            s.Kernel.Weights=[1e200;1e200];U=[1e200,2e200;3e200,4e200];
            test.verifyError(@()mdemat.common.fdm.applyStencil(s,U,backend="native"), ...
                'mdemat:fdm:NativeUnsupported');
            portable=mdemat.common.fdm.applyStencil(s,U,backend="matlab");
            automatic=mdemat.common.fdm.applyStencil(s,U,backend="auto");
            test.verifyTrue(isequaln(automatic,portable));test.verifyTrue(all(isinf(portable),'all'));
        end

        function explicitComplexStorageIsConsistentWithThePortableResult(test)
            [s,~]=indexedStencil();s.Kernel.Weights=complex(real(s.Kernel.Weights),zeros(size(s.Kernel.Weights)));
            U=complex(reshape(sin(1:10),5,2),zeros(5,2));
            portable=mdemat.common.fdm.applyStencil(s,U,backend="matlab");
            native=mdemat.common.fdm.applyStencil(s,U,backend="native");
            test.verifyEqual(native,portable,AbsTol=2e-14);
            test.verifyEqual(isreal(native),isreal(portable));
        end

        function complexCancellationKeepsThePortableStorageConvention(test)
            s=struct('Version',1,'SourceSize',2,'TargetSize',1,'DerivativeOrder',0, ...
                'Storage',"indexed",'Kernel',struct('RowOffsets',[1;3], ...
                'ColumnIds',[1;2],'Weights',[1;-1]),'Certificate',struct());
            U=[1+1i,2+2i;1+1i,2+2i];
            portable=mdemat.common.fdm.applyStencil(s,U,backend="matlab");
            test.verifyEqual(mdemat.common.fdm.applyStencil(s,U,backend="auto"),portable);
            test.verifyError(@()mdemat.common.fdm.applyStencil(s,U,backend="native"), ...
                'mdemat:fdm:NativeUnsupported');
        end

        function directMexBoundaryRejectsMalformedInputsBeforeIndexing(test)
            folder=fullfile(fileparts(which('mdemat.common.fdm.applyStencil')),'private');
            previous=pwd;guard=onCleanup(@()cd(previous));cd(folder);
            [s,~]=indexedStencil();s.Storage=char(s.Storage);U=ones(5,2);
            test.verifyError(@()invokeMex(),'mdemat:fdm:NativeArguments');
            test.verifyError(@()invokeWithoutOutput(s,U),'mdemat:fdm:NativeArguments');
            invalid={s,s,s,s,rmfield(s,'Kernel')};
            invalid{1}.Kernel.ColumnIds(1)=0;
            invalid{2}.Kernel.ColumnIds(1)=6;
            invalid{3}.Kernel.RowOffsets(3)=invalid{3}.Kernel.RowOffsets(2);
            invalid{4}.Kernel.Weights(1)=Inf;
            for k=1:numel(invalid)
                test.verifyError(@()invokeMex(invalid{k},U,'normal',2^28),'mdemat:fdm:InvalidStencil');
            end
            test.verifyError(@()invokeMex(3,U,'normal',2^28),'mdemat:fdm:InvalidStencil');
            test.verifyError(@()invokeMex(s,ones(4,2),'normal',2^28),'mdemat:fdm:Shape');
            test.verifyError(@()invokeMex(s,ones(5,2,2),'normal',2^28),'mdemat:fdm:NativeUnsupported');
            test.verifyError(@()invokeMex(s,sparse(U),'normal',2^28),'mdemat:fdm:NativeUnsupported');
            test.verifyError(@()invokeMex(s,U,'unknown',2^28),'mdemat:fdm:InvalidStencil');
            badMode=s;badMode.Storage=['indexed',char(0),'ignored'];
            test.verifyError(@()invokeMex(badMode,U,'normal',2^28),'mdemat:fdm:InvalidStencil');
            test.verifyError(@()invokeMex(s,U,['normal',char(0),'ignored'],2^28),'mdemat:fdm:InvalidStencil');
            test.verifyError(@()invokeMex(s,U,'normal',NaN),'mdemat:fdm:Capacity');
            test.verifyError(@()invokeMex(s,U,'normal',1),'mdemat:fdm:Capacity');
        end
    end
end

function value=invokeMex(varargin)
value=feval('stencilApplyMex',varargin{:});
end

function invokeWithoutOutput(s,U)
feval('stencilApplyMex',s,U,'normal',2^28);
end

function [s,A]=indexedStencil()
kernel=struct('RowOffsets',[1;3;5;7],'ColumnIds',[1;3;3;3;2;5], ...
    'Weights',[1+2i;-1i;2;-.5;-2+1i;3]);
s=struct('Version',1,'SourceSize',5,'TargetSize',3,'DerivativeOrder',0, ...
    'Storage',"indexed",'Kernel',kernel,'Certificate',struct());
A=[1+2i,0,-1i,0,0;0,0,1.5,0,0;0,-2+1i,0,0,3];
end

function [s,A]=uniformStencil()
n=11;factor=1+.3i;
boundary=struct('RowOffsets',[1;4;7],'ColumnIds',[1;2;3;n-2;n-1;n], ...
    'Weights',factor*[1;-2;1;1;-2;1]);
kernel=struct('InteriorRows',(2:n-1).','Offsets',[-1;0;1], ...
    'Weights',factor*[1;-2;1],'BoundaryRows',[1;n],'Boundary',boundary);
s=struct('Version',1,'SourceSize',n,'TargetSize',n,'DerivativeOrder',2, ...
    'Storage',"uniform",'Kernel',kernel,'Certificate',struct());
A=spdiags(factor*repmat([1,-2,1],n,1),-1:1,n,n);
A(1,:)=0;A(1,1:3)=factor*[1,-2,1];A(n,:)=0;A(n,n-2:n)=factor*[1,-2,1];
end
