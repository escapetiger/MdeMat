classdef TestDgMethodContracts < matlab.unittest.TestCase
    methods (TestClassSetup)
        function helpers(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')),'fixtures','methods')));
        end
    end
    methods (Test)
        function differentialFormDoesNotDependOnElementRepresentation(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],3);pages=reshape([1,2,4],1,1,3);
            penalty={'','central';'central',''};values=cell(2,2);
            elements={mdemat.common.fem.orthotopeExpansion(1,0),mdemat.common.fem.modalElement('interval',0)};
            for k=1:2
                space=mdemat.common.fem.Space(mesh,elements{k});one=space.fit(1);
                for j=1:2
                    forms=["advective","conservative"];
                    method=mdemat.custom.dg.AdjointAssembly(space,'periodic',penalty,differentialForm=forms(j));
                    pair=method.assemblePair(pages);values{k,j}=pair{2,1}{1}*one;
                    test.verifyEqual(space.integrationWeights().'*values{k,j},0,AbsTol=5e-13);
                end
                test.verifyEqual(values{k,1},zeros(size(one)),AbsTol=5e-13);
                test.verifyGreaterThan(norm(values{k,2}),.1);
            end
            test.verifyEqual(values{1,1},values{2,1},AbsTol=5e-13);
            test.verifyEqual(values{1,2},values{2,2},AbsTol=5e-13);
        end
        function weightedExtensionPreservesInheritedOrdinaryPair(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],3);
            penalty={'all','right';'left',''};
            elements={mdemat.common.fem.orthotopeExpansion(1,1),mdemat.common.fem.modalElement('interval',1)};
            for k=1:2
                space=mdemat.common.fem.Space(mesh,elements{k});
                ordinary=mdemat.custom.dg.AdjointAssembly(space,'dirichlet',penalty);
                weighted=mdemat.custom.dg.WeightedAdjointAssembly(space,'dirichlet',penalty);
                expected=ordinary.assemblePair(1);actual=weighted.assemblePair(1);
                gauge=weighted.assembleWeightedPair(1,2);
                b=ordinary.assembleBoundaryPair(1,@(x)x(1,:));
                inherited=weighted.assembleBoundaryPair(1,@(x)x(1,:));
                for i=1:2
                    for j=1:2
                        test.verifyEqual(actual{i,j}{1},expected{i,j}{1},AbsTol=2e-12);
                        % A*= -d/dx, A=+d/dx for a constant gauge;
                        % its jump term tests/trials u/a on both sides.
                        scale=1;
                        if i==1,scale=-1;end
                        if i==1&&j==1,scale=-1/4;end
                        test.verifyEqual(gauge{i,j}{1},scale*expected{i,j}{1},AbsTol=2e-12);
                        test.verifyEqual(inherited{i,j}{1},b{i,j}{1},AbsTol=2e-12);
                    end
                end
                mass=mdemat.common.fem.assembleMass(space);
                jump=mass*gauge{1,1}{1};
                v=sin((1:space.NGlobalDofs).')+1i*cos((1:space.NGlobalDofs).');
                test.verifyEqual(jump,jump',AbsTol=2e-12);
                test.verifyGreaterThanOrEqual(real(v'*jump*v),-2e-12);
            end
        end
        function borrowedPairChangeCannotPublishStaleCondensation(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],3),mdemat.common.fem.orthotopeExpansion(1,1));
            penalty={'all','right';'left',''};
            method=MutatingDiffusionProbe(space,'periodic',penalty);
            test.verifyError(@()method.assembleMatrix(1),'mdemat:dg:PairBindingChanged');
            test.verifyEmpty(fieldnames(method.Cache));
            actual=method.assembleMatrix(1);
            fresh=mdemat.custom.dg.EllipticAssembly(space,'dirichlet',penalty);
            test.verifyEqual(actual,fresh.assembleMatrix(1),AbsTol=2e-12);
        end
        function diffusionComposesTheActualPairWithoutInheritingItsReturnType(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],3),mdemat.common.fem.orthotopeExpansion(1,1));
            penalty={'all','right';'left',''};pair=PenaltyAssemblyProbe(space,'periodic',penalty);
            method=mdemat.custom.dg.EllipticAssembly(space,'periodic',penalty,pair=pair);
            A=method.assembleMatrix(1);D=pair.assemblePair(1);
            test.verifySameHandle(method.Pair,pair);
            test.verifyFalse(isa(method,'mdemat.custom.dg.AdjointAssembly'));
            test.verifyEqual(A,D{1,2}{1}*D{2,1}{1}+D{1,1}{1},AbsTol=2e-12);
            test.verifyGreaterThan(pair.PenaltyCalls,0);
        end
    end
end
