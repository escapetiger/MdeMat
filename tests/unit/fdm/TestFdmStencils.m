classdef TestFdmStencils < matlab.unittest.TestCase
    methods (Test)
        function smallMatrixHasIndependentRationalCoefficients(test)
            s=mdemat.common.fdm.axisStencil((0:4)',2,width=3,boundaryWidth=4,uniform=true);
            A=mdemat.common.fdm.stencilMatrix(s);
            expected=[2,-5,4,-1,0;1,-2,1,0,0;0,1,-2,1,0;0,0,1,-2,1;0,-1,4,-5,2];
            test.verifyEqual(full(A),expected,AbsTol=1e-13);
            U=[(0:4)'.^3,1i*(0:4)'.^2];
            test.verifyEqual(mdemat.common.fdm.applyStencil(s,U),A*U,AbsTol=2e-13);
            test.verifyEqual(string(s.Storage),"uniform");
        end
        function nonuniformDirectionalAndPeriodicCoordinates(test)
            x=[0;.07;.19;.4;.66;1];
            for side=["centered","forward","backward"]
                s=mdemat.common.fdm.axisStencil(x,1,width=4,boundaryWidth=4,side=side);
                test.verifyEqual(mdemat.common.fdm.applyStencil(s,x.^3),3*x.^2,AbsTol=5e-13);
            end
            x=(0:15)'*2*pi/16;s=mdemat.common.fdm.axisStencil(x,1,width=5,closure="periodic",period=2*pi);
            A=mdemat.common.fdm.stencilMatrix(s);h=2*pi/16;
            test.verifyEqual(full(A(1,[15,16,1,2,3])),[1,-8,0,8,-1]/(12*h),AbsTol=1e-14);
            test.verifyLessThan(norm(A*sin(x)-cos(x),Inf),1e-3);
        end
        function rectangularGhostTransposeAndComplexAdjoint(test)
            s=mdemat.common.fdm.axisStencil((0:4)',1,width=3,closure="ghost",ghostNodes=[-1;5]);
            % Complex weights exercise conjugation independently of geometry.
            s.Kernel.Weights=s.Kernel.Weights*(1+2i);A=mdemat.common.fdm.stencilMatrix(s);
            U=reshape(sin(1:14),7,2)+1i;V=reshape(cos(1:10),5,2)-2i;
            test.verifyEqual(mdemat.common.fdm.applyStencil(s,U),A*U,AbsTol=1e-13);
            test.verifyEqual(mdemat.common.fdm.applyStencil(s,V,operation="transpose"),A.'*V,AbsTol=1e-13);
            test.verifyEqual(mdemat.common.fdm.applyStencil(s,V,operation="adjoint"),A'*V,AbsTol=1e-13);
            test.verifyEqual(sum(conj(V).*(A*U),'all'),sum(conj(A'*V).*U,'all'),AbsTol=1e-12);
        end
        function malformedRecordsAndOverwideRequestsAreRejected(test)
            x=(0:4)';test.verifyError(@() mdemat.common.fdm.axisStencil(x,1,width=6),'mdemat:fdm:StencilWidth');
            test.verifyError(@() mdemat.common.fdm.axisStencil(x,1,closure="periodic",period=4),'mdemat:fdm:InvalidPeriod');
            s=mdemat.common.fdm.axisStencil(x,1);s.Kernel.ColumnIds(1)=0;
            test.verifyError(@() mdemat.common.fdm.stencilMatrix(s),'mdemat:fdm:InvalidStencil');
            s=mdemat.common.fdm.axisStencil(x,1);
            test.verifyError(@() mdemat.common.fdm.stencilMatrix(s,maxBytes=1),'mdemat:fdm:Capacity');
        end
    end
end
