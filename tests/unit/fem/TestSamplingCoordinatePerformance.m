classdef TestSamplingCoordinatePerformance < matlab.unittest.TestCase
    % Exact comparison with the original affine geometry evaluation order.
    methods (Test)
        function standardNativeAndCompiledGridsKeepEveryCoordinateExactly(test)
            types=["interval","quadrilateral","hexahedron"];
            axes={[-.7,-.1,.4,1.3],[10,10.2,11],[-4,-3.2,-2]};
            bounds=[-.7,1.3,10,11,-4,-2];resolution=[3,2,2];
            for d=1:3
                meshes={mdemat.data.mesh.Grid(axes(1:d)), ...
                    mdemat.data.mesh.Grid.uniform(bounds(1:2*d),resolution(1:d))};
                for model=1:2
                    mesh=meshes{model};
                    elements={mdemat.common.fem.lagrangeElement(types(d),1), ...
                        mdemat.common.fem.orthotopeExpansion(d,1,pattern="P")};
                    for method=1:2
                        space=mdemat.common.fem.Space(mesh,elements{method});
                        nodes=repmat([-.4,0,.2],d,1);nodes(end,:)=fliplr(nodes(end,:));
                        selections={[space.NMeshElements,1,2,space.NMeshElements],[],1:space.NMeshElements};
                        for k=1:numel(selections)
                            ids=selections{k};
                            actual=mdemat.common.fem.internal.samplingCoordinates(space,nodes,ids);
                            test.verifyEqual(actual,scalarCoordinates(space,nodes,ids));
                        end
                        empty=mdemat.common.fem.internal.samplingCoordinates(space,zeros(d,0),[2,1]);
                        test.verifyEqual(empty,scalarCoordinates(space,zeros(d,0),[2,1]));
                    end
                end
            end
        end
        function translatedTinyUniformAndExplicitGridsPreserveTheOriginalAssociation(test)
            bounds=[1e5,1e5+1e-6,-2e5,-2e5+2e-6];
            uniform=mdemat.data.mesh.Grid.uniform(bounds,[7,3]);
            explicit=mdemat.data.mesh.Grid(uniform.Vertices);
            nodes=[-.5,-.31,0,.13,.5;.5,.17,0,-.23,-.5];
            for mesh={uniform,explicit}
                space=mdemat.common.fem.Space(mesh{1},mdemat.common.fem.orthotopeExpansion(2,1));
                ids=[21,9,1,9];
                test.verifyEqual(mdemat.common.fem.internal.samplingCoordinates(space,nodes,ids), ...
                    scalarCoordinates(space,nodes,ids));
            end
        end
        function sparseSingleComplexAndNonfiniteNodesRetainTheScalarPath(test)
            mesh=mdemat.data.mesh.Grid({[0,.3,1],[2,2.4,3]});
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(2,1));
            nodes=[-.3,.1,.4;.2,-.1,-.4];
            variants={single(nodes),sparse(nodes),nodes+1i/7,[NaN,.1;.2,Inf]};
            for k=1:numel(variants)
                points=variants{k};ids=[4,1,4];
                try
                    expected=scalarCoordinates(space,points,ids);
                catch failure
                    test.verifyError(@()mdemat.common.fem.internal.samplingCoordinates(space,points,ids),failure.identifier);
                    continue
                end
                actual=mdemat.common.fem.internal.samplingCoordinates(space,points,ids);
                test.verifyTrue(isequaln(actual,expected));
            end
        end
        function boundedChunksRetainPointCellOrderAcrossTheirBoundary(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1,-1,2],[9,8]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(2,0));
            nodes=[linspace(-.5,.5,4096);linspace(.5,-.5,4096)];ids=[72:-1:1,72];
            actual=mdemat.common.fem.internal.samplingCoordinates(space,nodes,ids);
            test.verifyEqual(actual,scalarCoordinates(space,nodes,ids));
            test.verifyEqual(actual(:,1:4096),actual(:,end-4095:end));
        end
        function derivedSpaceKeepsItsRealGeometryStageAndFailure(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1,2,3],[2,2]);
            space=SamplingCellGeometryProbe(mesh,mdemat.common.fem.orthotopeExpansion(2,1),[.125;-.25]);
            nodes=[-.3,.1;.2,-.1];ids=[4,1,4];
            expected=scalarCoordinates(space,nodes,ids);space.resetCalls();
            test.verifyEqual(mdemat.common.fem.internal.samplingCoordinates(space,nodes,ids),expected);
            test.verifyEqual(space.Calls,numel(ids));
            space.resetCalls();space.FailCell=2;
            test.verifyError(@()mdemat.common.fem.internal.samplingCoordinates(space,nodes,[1,2]),'mdemat:test:SamplingGeometry');
            test.verifyEqual(space.Calls,2);
        end
        function derivedMeshKeepsItsRealCollocationStage(test)
            mesh=SamplingGridProbe({[0,.3,1],[2,2.4,3]},[.125;-.25]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(2,1));
            nodes=[-.3,.1;.2,-.1];ids=[4,1,4];
            expected=scalarCoordinates(space,nodes,ids);mesh.resetCalls();
            test.verifyEqual(mdemat.common.fem.internal.samplingCoordinates(space,nodes,ids),expected);
            test.verifyEqual(mesh.Calls,2*numel(ids));
        end
    end
end

function coordinates=scalarCoordinates(space,nodes,elements)
d=space.NDims;nq=size(nodes,2);coordinates=zeros(d,nq,numel(elements));
for k=1:numel(elements)
    geometry=space.cellGeometry(elements(k));
    coordinates(:,:,k)=geometry.Origin+geometry.Jacobian*nodes;
end
coordinates=reshape(coordinates,d,[]);
end
