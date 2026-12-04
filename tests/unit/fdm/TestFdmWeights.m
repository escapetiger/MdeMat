classdef TestFdmWeights < matlab.unittest.TestCase
    methods (Test)
        function exactClassicalFormulasAndMoments(test)
            x=[-2;-1;0;1;2];[W,c]=mdemat.common.fdm.weights(0,x,0:4);
            expected=[0,1/12,-1/12,-1/2,1;0,-2/3,4/3,1,-4;1,0,-5/2,0,6;0,2/3,4/3,-1,-4;0,-1/12,-1/12,1/2,1];
            test.verifyEqual(W,expected,AbsTol=2e-14);
            for r=0:4
                target=zeros(1,5);target(r+1)=factorial(r);
                test.verifyEqual((x.^r).'*W,target,AbsTol=2e-13);
            end
            test.verifyEqual(c.PolynomialDegree,4);test.verifyLessThan(max(c.MomentResiduals,[],'all'),1e-13);
        end
        function nonuniformNodesPermutationAndScaling(test)
            x=[-.7;.1;.3;.9;1.7];x0=.35;[w,c]=mdemat.common.fdm.weights(x0,x,[1,3]);
            test.verifyEqual((x.^4).'*w,[4*x0^3,24*x0],AbsTol=2e-12);
            p=[5,2,4,1,3];wp=mdemat.common.fdm.weights(x0,x(p),[1,3]);
            test.verifyEqual(wp,w(p,:),AbsTol=1e-12);
            scaled=mdemat.common.fdm.weights(pow2(x0,20),pow2(x,20),[1,3]);
            test.verifyEqual(scaled,w.*[2^-20,2^-60],RelTol=1e-13,AbsTol=1e-30);
            test.verifyGreaterThan(c.MinimumSeparation,0);
        end
        function extremeCoordinatesDoNotOverflowBeforeSubtracting(test)
            x=[-realmax;0;realmax];w=mdemat.common.fdm.weights(0,x,1);
            test.verifyTrue(all(isfinite(w)));test.verifyLessThan(w(1),0);test.verifyGreaterThan(w(3),0);
            test.verifyEqual(w(1),-w(3));
            x0=1e300;h=eps(x0);nodes=x0+(-2:2)'*h;
            w=mdemat.common.fdm.weights(x0,nodes,1);
            test.verifyEqual((nodes-x0).'*w,1,AbsTol=1e-13);
        end
        function invalidAndUnrepresentableRequestsAreExplicit(test)
            test.verifyError(@() mdemat.common.fdm.weights(0,[0;0;1],1),'mdemat:fdm:DuplicateNodes');
            test.verifyError(@() mdemat.common.fdm.weights(0,[0;1],2),'mdemat:fdm:DerivativeOrder');
            test.verifyError(@() mdemat.common.fdm.weights(0,[-1;0;1],1,maxBytes=8),'mdemat:fdm:Capacity');
            test.verifyError(@() mdemat.common.fdm.weights(0,[0;realmin*eps],1),'mdemat:fdm:UnrepresentableWeights');
            test.verifyEqual(mdemat.common.fdm.weights(3,3,0),1);
        end
    end
end
