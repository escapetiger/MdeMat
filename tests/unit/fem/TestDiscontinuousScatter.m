classdef TestDiscontinuousScatter < matlab.unittest.TestCase
    methods (Test)
        function sparseScatterAddsRepeatedBlocksAndDropsAbsentNeighbors(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2), ...
                mdemat.common.fem.orthotopeExpansion(1, 1));
            local=[1,2;3,4];
            A=mdemat.common.fem.scatterMatrix(space,space,mdemat.common.fem.localMatrixBlock(space,space,local,testElements=[1;1;2],trialElements=[1;1;0]));
            test.verifyTrue(issparse(A));
            test.verifyEqual(full(A),blkdiag(2*local,zeros(2)));
            test.verifyEqual(reshape(mdemat.common.fem.dofIndices(space,[2,1],[2,1]),[],1),[4;3;2;1]);
            empty=mdemat.common.fem.scatterMatrix(space,space,mdemat.common.fem.localMatrixBlock(space,space,local,testElements=[]));
            test.verifyEqual(size(empty),[4,4]); test.verifyEqual(nnz(empty),0);
        end
        function emptyVectorSelectionsPreserveAllDeclaredFieldAxes(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2), ...
                mdemat.common.fem.orthotopeExpansion(1, 1));
            packed=reshape(1:12,4,3);
            emptyDofs=mdemat.common.fem.scatterVector(space,mdemat.common.fem.localLoadBlock(space,packed,testDofs=[]));
            test.verifySize(emptyDofs,[4,3]); test.verifyEqual(nnz(emptyDofs),0);
            tensor=reshape(packed,2,2,3);
            test.verifyEqual(mdemat.common.fem.scatterVector(space,mdemat.common.fem.localLoadBlock(space,tensor,testDofs=[])),emptyDofs);
            noCells=mdemat.common.fem.scatterVector(space,mdemat.common.fem.localLoadBlock(space,zeros(2,0,3),testElements=[]));
            test.verifySize(noCells,[4,3]); test.verifyEqual(nnz(noCells),0);
            packedEmpty=mdemat.common.fem.scatterVector(space,mdemat.common.fem.localLoadBlock(space,zeros(0,3),testElements=[]));
            test.verifySize(packedEmpty,[4,3]);
            test.verifySize(mdemat.common.fem.scatterVector(space,mdemat.common.fem.localLoadBlock(space,zeros(4,0))),[4,0]);
        end
        function massProjectionAndMultiplicationHavePhysicalPolynomialMeaning(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,0.2,1]}), ...
                mdemat.common.fem.orthotopeExpansion(1, 2));
            projected=mdemat.common.fem.projectField(space,@(x) [1+x;1i*x.^2]);
            X=space.Element.Volume.Nodes; physical=space.Mesh.collocate(X);
            test.verifyEqual(space.eval(X,projected),[1+physical;1i*physical.^2].',AbsTol=2e-14);
            M=mdemat.common.fem.multiplicationMatrix(space,@(x) 1+x);
            test.verifyEqual(full(M*space.fit(1)),full(space.fit(@(x)1+x)),AbsTol=2e-14);
            test.verifyEqual(space.integrationWeights().'*projected,[1.5,1i/3],AbsTol=2e-14);
        end
        function femCodecCannotConstructCustomCharacteristicElements(test)
            element=mdemat.custom.sldg.CharacteristicElement(mdemat.common.fem.orthotopeExpansion(1, 1));
            descriptor=mdemat.custom.sldg.describeElement(element);
            test.verifyError(@() mdemat.common.fem.restoreSpace(descriptor),'mdemat:persistence:UnsupportedTag');
            restored=mdemat.custom.sldg.restoreElement(descriptor);
            test.verifyEqual(restored.Volume.Values,element.Volume.Values);
        end
    end
end
