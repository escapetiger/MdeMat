classdef TestConservationLawFlux < matlab.unittest.TestCase
    methods (Test)
        function rusanovIsConsistentAndConservativeForSystems(test)
            flux=mdemat.custom.dg.RusanovFlux();normal=[.6;.8];
            left=[1,2,3;4,-2,1];right=[2,-1,4;1,3,-2];
            FL=physical(left);FR=physical(right);alpha=[3,4,5];
            expected=normal(1)*reshape((FL(:,1,:)+FR(:,1,:))/2,2,3)+ ...
                normal(2)*reshape((FL(:,2,:)+FR(:,2,:))/2,2,3)-(right-left).*alpha/2;
            actual=flux.evaluate(left,right,FL,FR,normal,alpha);
            test.verifyEqual(actual,expected,AbsTol=2e-15);
            test.verifyEqual(flux.evaluate(right,left,FR,FL,-normal,alpha),-actual,AbsTol=2e-15);
            test.verifyEqual(flux.evaluate(left,left,FL,FL,normal,alpha), ...
                normal(1)*reshape(FL(:,1,:),2,3)+normal(2)*reshape(FL(:,2,:),2,3),AbsTol=2e-15);
        end
        function physicalDirectionAndPointAxesAreNotInterchangeable(test)
            flux=mdemat.custom.dg.RusanovFlux();U=ones(2,3);F=ones(2,2,3);
            test.verifyError(@()flux.evaluate(U,U,permute(F,[1,3,2]),F,[1;0],ones(1,3)), ...
                'mdemat:dg:NumericalFluxShape');
            test.verifyError(@()flux.evaluate(U,U,F,F,[1;0],ones(3,1)), ...
                'mdemat:dg:WaveSpeedShape');
            test.verifyError(@()flux.evaluate(U,U,F,F,[1;0],-1), ...
                'MATLAB:validators:mustBeNonnegative');
        end
    end
end
function F=physical(U)
F=zeros(2,2,size(U,2));F(:,1,:)=reshape([1,.3;.3,-.5]*U,2,1,[]);
F(:,2,:)=reshape([.2,-.1;-.1,.7]*U,2,1,[]);
end
