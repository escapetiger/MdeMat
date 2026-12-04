classdef TestScatterAcceleration < matlab.unittest.TestCase
    % Incidence is independent of value storage and repeated cells add.
    methods (Test)
        function rectangularComplexBlocksRetainSharedAndRepeatedDofs(test)
            mesh=mdemat.data.mesh.Grid({[0,.2,.7,1]});
            a=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",2));
            b=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1));
            left=[1,2,2,3,0];right=[2,1,1,3,2];
            values=reshape(sin(1:30)+1i*cos(2:31),3,2,5);
            block=mdemat.common.fem.localMatrixBlock(a,b,values, ...
                testElements=left,trialElements=right,testDofs=[3,1,3],trialDofs=[2,1]);
            actual=mdemat.common.fem.scatterMatrix(a,b,block);
            expected=zeros(a.NGlobalDofs,b.NGlobalDofs);
            % Literal local indices include repeated selections; no COO
            % conversion or packed sparse construction supplies the oracle.
            for cell=1:numel(left)
                if left(cell)==0||right(cell)==0,continue;end
                rows=a.dofIndices(left(cell));columns=b.dofIndices(right(cell));
                for i=[3,1,3]
                    for j=[2,1]
                        expected(rows(i),columns(j))=expected(rows(i),columns(j))+values(i,j,cell);
                    end
                end
            end
            test.verifyTrue(issparse(actual));
            test.verifyEqual(full(actual),expected,AbsTol=2e-15);
        end

        function singleValuesDoNotRoundLargeIntegerIncidence(test)
            % The affine Grid and the selected sparse column stay small;
            % neither vertices nor a global coefficient array is expanded.
            mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1],[4097,4097]);
            element=mdemat.common.fem.orthotopeExpansion(2,0);
            large=mdemat.common.fem.Space(mesh,element);
            small=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1,0,1],[1,1]),element);
            ids=[2^24+1;2^24+2];values=single([1.25,2.5]);
            block=mdemat.common.fem.localMatrixBlock(large,small,reshape(values,1,1,2), ...
                testElements=ids,trialElements=[1;1]);
            [rows,columns,payload]=find(mdemat.common.fem.scatterMatrix(large,small,block));
            test.verifyEqual(rows,ids);test.verifyEqual(columns,[1;1]);
            test.verifyEqual(payload,double(values(:)));
            block=mdemat.common.fem.localLoadBlock(large,values,testElements=ids);
            [rows,columns,payload]=find(mdemat.common.fem.scatterVector(large,block));
            test.verifyEqual(rows,ids);test.verifyEqual(columns,[1;1]);
            test.verifyEqual(payload,double(values(:)));
        end

        function complexMultifieldLoadsAddWithOriginalFieldAxes(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],3), ...
                mdemat.common.fem.orthotopeExpansion(1,1));
            elements=[2,0,2,1];values=reshape(1:24,2,4,3)+1i*reshape(24:-1:1,2,4,3);
            block=mdemat.common.fem.localLoadBlock(space,values,testElements=elements,testDofs=[2,1,2]);
            actual=mdemat.common.fem.scatterVector(space,block);expected=zeros(space.NGlobalDofs,3);
            for field=1:3
                for cell=1:numel(elements)
                    if elements(cell)==0,continue;end
                    ids=space.dofIndices(elements(cell));
                    for local=[2,1,2]
                        expected(ids(local),field)=expected(ids(local),field)+values(local,cell,field);
                    end
                end
            end
            test.verifyEqual(full(actual),expected);
            packed=reshape(values,space.NLocalDofs*numel(elements),3);
            test.verifyEqual(mdemat.common.fem.scatterVector(space, ...
                mdemat.common.fem.localLoadBlock(space,packed,testElements=elements,testDofs=[2,1,2])),actual);
        end

        function selectedNonfiniteValuesKeepTheirExplicitRejection(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2), ...
                mdemat.common.fem.orthotopeExpansion(1,0));
            matrix=mdemat.common.fem.localMatrixBlock(space,space,NaN,testElements=1);
            test.verifyError(@()mdemat.common.fem.scatterMatrix(space,space,matrix),'mdemat:linalg:TripletValues');
            load=mdemat.common.fem.localLoadBlock(space,[1,Inf],testElements=[1,2]);
            test.verifyError(@()mdemat.common.fem.scatterVector(space,load),'mdemat:linalg:TripletValues');
            % A missing neighbor contributes nothing, including its payload.
            dropped=mdemat.common.fem.localMatrixBlock(space,space,NaN,testElements=1,trialElements=0);
            test.verifyEqual(nnz(mdemat.common.fem.scatterMatrix(space,space,dropped)),0);
        end
    end
end
