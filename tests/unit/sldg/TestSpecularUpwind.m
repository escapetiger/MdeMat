classdef TestSpecularUpwind < matlab.unittest.TestCase
    methods (Test)
        function singleCellP0IsAnIndependentTwoStreamExchangeGenerator(test)
            L=2;c=.7;space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([1,3],1), ...
                mdemat.common.fem.orthotopeExpansion(1,0));
            owner=mdemat.custom.dg.UpwindAssembly(space,'reflecting');V=[-c,c];
            test.verifyEqual(full(owner.assembleMatrix(V)),(c/L)*[1,-1;-1,1],AbsTol=8e-12);
            test.verifyEqual(owner.assembleVector(V,V),sparse(2,1));
        end

        function jointOperatorAgreesWithIndependentConservationLawResidual(test)
            for d=1:2
                axes={[-.5,-.2,.3,1],[0,.3,1]};V=orbit([.8;1.1],d);nv=size(V,2);
                for recipe=[false,true]
                    if recipe
                        types=["interval","quadrilateral"];element=mdemat.common.fem.modalElement(types(d),1);
                    else
                        element=mdemat.common.fem.orthotopeExpansion(d,1);
                    end
                    space=mdemat.common.fem.Space(mdemat.data.mesh.Grid(axes(1:d)),element);
                    owner=mdemat.custom.dg.UpwindAssembly(space,'reflecting');A=owner.assembleMatrix(V);
                    C=reshape(sin((1:space.NGlobalDofs*nv)/7),space.NGlobalDofs,nv);
                    permutation=mdemat.common.geometry.reflectionPartners(V);
                    p=mdemat.application.hyperbolic.conservationLawProblem(@flux,@wave,ones(nv,1), ...
                        components=nv,boundaryType="exterior",boundaryState=@ghost);
                    reference=mdemat.custom.dg.ConservationLawAssembly(space,boundaryType="exterior");
                    expected=reference.residual(C,0,p);
                    test.verifyEqual(reshape(-A*C(:),size(C)),expected,AbsTol=8e-11);
                    verifyGenerator(test,space,V,A);
                end
            end
            function F=flux(~,~,U)
                F=reshape(U,nv,1,[]).*reshape(V.',nv,d,1);
            end
            function value=wave(X,~,~,~,normal)
                value=max(abs(V.'*normal),[],1)+zeros(1,size(X,2));
            end
            function value=ghost(~,~,minus,normal)
                [~,axis]=max(abs(normal));value=minus(permutation(:,axis),:);
            end
        end
    end
end

function V=orbit(c,d)
V=zeros(d,2^d);
for a=1:d,V(a,:)=c(a)*(1-2*mod(floor((0:2^d-1)/2^(a-1)),2));end
end
function verifyGenerator(test,space,V,A)
nv=size(V,2);one=repmat(space.fit(1),nv,1);ell=repmat(space.integrationWeights(),nv,1);
M=kron(eye(nv),mdemat.common.fem.assembleMass(space));
test.verifyEqual(A*one,zeros(size(one)),AbsTol=8e-11);
test.verifyEqual(ell.'*A,zeros(size(ell.')),AbsTol=8e-11);
u=sin((1:numel(one)).'/3)+1i*cos((1:numel(one)).'/7);
test.verifyGreaterThanOrEqual(real(u'*M*A*u),-8e-11*max(1,real(u'*M*u)));
end
