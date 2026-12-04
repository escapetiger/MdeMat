classdef TestBarycentricInterpolation < matlab.unittest.TestCase
    methods (Test)
        function polynomialAndNodeReproduction(test)
            x=cos((0:19)'*pi/19); w=mdemat.common.interpolate.barycentricWeights(x);
            q=linspace(-1,1,231)'; y=x.^7-2*x.^3+3;
            v=mdemat.common.interpolate.barycentric(x,w,y,q);
            test.verifyEqual(v,q.^7-2*q.^3+3,AbsTol=3e-14);
            test.verifyEqual(mdemat.common.interpolate.barycentric(x,w,y,x),y);
            T=mdemat.common.interpolate.barycentricMatrix(x,w,q);
            test.verifyEqual(T*y,v,AbsTol=2e-14);
            test.verifyEqual(sum(T,2),ones(size(q)),AbsTol=2e-14);
        end
        function complexFieldsAndOrdering(test)
            x=[2;-1;0;1]; w=mdemat.common.interpolate.barycentricWeights(x);
            samples=reshape((1+2i)*x.^2*(1:6),4,2,3); q=[0.25;-0.75];
            v=mdemat.common.interpolate.barycentric(x,w,samples,q,maxWorkBytes=6*4*8);
            test.verifySize(v,[2,2,3]);
            test.verifyEqual(v,reshape((1+2i)*q.^2*(1:6),2,2,3),AbsTol=2e-14);
            test.verifyEqual(mdemat.common.interpolate.barycentric(x,1e100*w,samples,q),v,AbsTol=2e-14);
        end
        function nearNodeAndAffineCoordinates(test)
            x=[-1;0;1]; w=mdemat.common.interpolate.barycentricWeights(x);
            q=[eps;-eps;1-eps];
            v=mdemat.common.interpolate.barycentric(x,w,x,q);
            test.verifyEqual(v(1:2),q(1:2),AbsTol=eps^2);
            test.verifyNotEqual(v(1:2),zeros(2,1));
            test.verifyEqual(v(3),q(3),RelTol=4*eps);
            a=1e120; z=a*x+2*a; wz=mdemat.common.interpolate.barycentricWeights(z);
            test.verifyEqual(mdemat.common.interpolate.barycentric(z,wz,x.^2,a*[.25;.75]+2*a),[.25;.75].^2,AbsTol=1e-14);
        end
        function singletonEmptyAndSinglePrecision(test)
            test.verifyEqual(mdemat.common.interpolate.barycentric(2,1,[3,4i],[1;7]),[3,4i;3,4i]);
            test.verifySize(mdemat.common.interpolate.barycentric([0;1],[1;-1],[0;1],zeros(0,1)),[0,1]);
            x=single([-1;0;1]); w=mdemat.common.interpolate.barycentricWeights(x);
            v=mdemat.common.interpolate.barycentric(x,w,x.^2,single(.5));
            test.verifyClass(v,'single'); test.verifyEqual(v,single(.25),AbsTol=single(3e-7));
        end
        function invalidDataAndBudgets(test)
            test.verifyError(@()mdemat.common.interpolate.barycentricWeights([1;1]),'mdemat:interpolate:RepeatedNodes');
            test.verifyError(@()mdemat.common.interpolate.barycentric([0;1],[0;1],[1;2],.5),'mdemat:interpolate:Weights');
            test.verifyError(@()mdemat.common.interpolate.barycentric([0;1],[1;-1],[1,2],.5),'mdemat:interpolate:Samples');
            test.verifyError(@()mdemat.common.interpolate.barycentric([0;1],[1;-1],[1;2],.5,maxWorkBytes=1),'mdemat:interpolate:MemoryBudget');
            test.verifyError(@()mdemat.common.interpolate.barycentricMatrix([0;1],[1;-1],[0;.5;1],maxBytes=48),'mdemat:interpolate:MemoryBudget');
        end
    end
end
