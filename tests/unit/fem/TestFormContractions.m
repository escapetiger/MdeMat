classdef TestFormContractions < matlab.unittest.TestCase
    % Independent signed/complex/component oracles for local contractions.
    methods (Test)
        function rectangularComponentContractionsKeepHermitianAndSignedPairing(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],1);
            left=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",4));
            right=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",3));
            form=FormContractionProbe(left,right);
            stream=RandStream('mt19937ar','Seed',441);
            for n=[1,2,4,9]
                for nq=[1,11]
                    T=randn(stream,5,n,nq)+1i*randn(stream,5,n,nq);
                    U=randn(stream,4,n,nq)+1i*randn(stream,4,n,nq);
                    C=randn(stream,n,n,nq)+1i*randn(stream,n,n,nq);
                    w=cos(1:nq);expected=componentOracle(T,U,C,w,-.37);
                    actual=form.contract(T,U,C,w,-.37);
                    test.verifyEqual(actual,expected,AbsTol=4e-12);
                end
            end
        end
        function singlePairingRetainsItsPrecisionAndOriginalPointwiseAssociation(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],1);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1));
            form=FormContractionProbe(space);
            T=reshape(single(1:12),2,2,3)*(1+.2i);U=T/3;
            C=repmat(single([2,-1;3,4]),1,1,3);w=[1,-.5,.25];
            expected=zeros(2,'single');
            for q=1:3,expected=expected+conj(T(:,:,q))*C(:,:,q)*U(:,:,q).'*w(q);end
            actual=form.contract(T,U,C,w,1);
            test.verifyClass(actual,'single');test.verifyEqual(actual,expected);
        end
        function earlyMeasureScalingCannotSilentlyUnderflowOrOverflow(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],1);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("interval",0));
            form=FormContractionProbe(space);
            inputs={realmin,1e300,1e-300;1e300,1e-300,1e300; ...
                1+1i*realmin,1e300,1e-300};
            for k=1:size(inputs,1)
                T=inputs{k,1};U=inputs{k,2};w=inputs{k,3};
                expected=(conj(T)*U)*w;
                test.verifyEqual(form.contract(T,U,1,w,1),expected);
            end
        end
        function differentSpacesUseTheirOwnPhysicalDualStages(test)
            mesh=mdemat.data.mesh.Grid({[0,.3,1]});
            a=mdemat.common.fem.Space(mesh,ScaledLagrangeProbe(2));
            b=mdemat.common.fem.Space(mesh,ScaledLagrangeProbe(3));
            pair=FormContractionProbe(a,b);xi=[-.2,.1];
            [T,U]=pair.tables(xi,2,1);
            test.verifyEqual(2*T.Values,3*U.Values,AbsTol=4e-14);
            test.verifyEqual(2*T.Gradients,3*U.Gradients,AbsTol=4e-14);
            same=FormContractionProbe(a);[T,U]=same.tables(xi,2,1);
            test.verifyEqual(T,U);
        end
        function zeroReactionDoesNotBypassDerivedOrCallbackStages(test)
            mesh=mdemat.data.mesh.Grid({[0,.3,1]});
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",2));
            K=mdemat.common.fem.assembleStiffness(space);M=mdemat.common.fem.assembleMass(space);
            form=ReactionStiffnessProbe(space);actual=form.assemble();
            test.verifyEqual(full(actual),full(K+M),AbsTol=7e-14);
            test.verifyEqual(form.ReactionCalls,space.NMeshElements);
            calls=0;callback=mdemat.common.fem.StiffnessForm(space,reaction=@zero);
            test.verifyEqual(full(callback.assemble()),full(K),AbsTol=7e-14);
            test.verifyEqual(calls,space.NMeshElements);
            function value=zero(X)
                calls=calls+1;value=zeros(1,size(X,2));
            end
        end
        function cellTablesRetainEmptySelectionAndRepeatedCellAxes(test)
            mesh=mdemat.data.mesh.Grid({[0,.3,1]});
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1));
            xi=[-.2,.1];empty=mdemat.common.fem.cellTabulation(space,xi,elements=[]);
            test.verifySize(empty.Values,[2,1,2,0]);
            test.verifySize(empty.Gradients,[2,1,1,2,0]);
            test.verifySize(empty.Hessians,[2,1,1,2,0]);
            selected=mdemat.common.fem.cellTabulation(space,xi,elements=[2,1,2],derivativeOrder=0);
            test.verifyEqual(selected.Values(:,:,:,1),selected.Values(:,:,:,3));
            test.verifyEqual(selected.Gradients,zeros(2,1,1,2,3));
            test.verifyEqual(selected.Hessians,zeros(2,1,1,2,3));
            expected=[.5-xi;.5+xi];
            test.verifyEqual(reshape(selected.Values(:,:,1,:),2,3), ...
                repmat(expected(:,1),1,3),AbsTol=3e-14);
        end
    end
end

function A=componentOracle(T,U,C,w,determinant)
% Deliberately use scalar component sums, without matrix/page contractions.
A=zeros(size(T,1),size(U,1));
for i=1:size(T,1)
    for j=1:size(U,1)
        for q=1:numel(w)
            local=0;
            for a=1:size(C,1)
                for b=1:size(C,2)
                    local=local+conj(T(i,a,q))*C(a,b,q)*U(j,b,q);
                end
            end
            A(i,j)=A(i,j)+local*abs(determinant)*w(q);
        end
    end
end
end
