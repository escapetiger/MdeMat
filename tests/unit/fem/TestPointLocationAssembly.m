classdef TestPointLocationAssembly < matlab.unittest.TestCase
    methods (Test)
        function unsortedStagesKeepTheirInputsAndReturnOrderedCsr(test)
            mesh = mdemat.data.mesh.Grid.uniform([0,1,0,1],[2,2]);
            locator = ReversedGridPointLocator(mesh,chunkSize=2);
            points = [.5,.25,-.1;.5,.25,.1];
            result = locator.locate(points);
            test.verifyEqual(result.PointIndices,[1,1,1,1,2]);
            test.verifyEqual(result.Cells,[1,2,3,4,1]);
            test.verifyEqual(result.ReferenceCoordinates, ...
                [.5,-.5,.5,-.5,0;.5,.5,-.5,-.5,0]);
            test.verifyEqual(result.Offsets,[1,5,6,6]);
            test.verifyEqual(result.Outside,[false,false,true]);
            test.verifyEqual(result.Coordinates,points);
            test.verifyEqual(locator.CandidateCalls,6);
            test.verifyEqual(locator.MappingCalls,3);
            % Sorting belongs to accepted output records, after the actual
            % overridden mapping has received the original descending IDs.
            test.verifyEqual(locator.MappingInputs,{[2,1],[4,3],1});
        end

        function oneUnsortedChunkRetainsReferenceColumnAssociations(test)
            mesh = mdemat.data.mesh.Grid.uniform([0,1,0,1],[2,2]);
            locator = ReversedGridPointLocator(mesh,chunkSize=4);
            result = locator.locate([.5;.5]);
            test.verifyEqual(locator.MappingInputs,{[4,3,2,1]});
            test.verifyEqual(result.Cells,1:4);
            test.verifyEqual(result.ReferenceCoordinates, ...
                [.5,-.5,.5,-.5;.5,.5,-.5,-.5]);
            test.verifyEqual(result.Offsets,[1,5]);
            test.verifyEqual(locator.CandidateCalls,1);
            test.verifyEqual(locator.MappingCalls,1);
        end

        function disjointSelectionValidationStillPrecedesMapping(test)
            mesh = mdemat.data.mesh.Grid.uniform([0,1,0,1],[2,2]);
            locator = ReversedGridPointLocator(mesh,chunkSize=2,badCandidates=true);
            test.verifyError(@()locator.locate([.5;.5]),'mdemat:geometry:PointLocationStage');
            test.verifyEqual(locator.CandidateCalls,1);
            test.verifyEqual(locator.MappingCalls,0);
        end

        function simplexClosedFacetsAndOutsideOffsetsKeepTheirDefinition(test)
            mesh = mdemat.data.mesh.Triangulation( ...
                [0,0;1,0;0,1;1,1],[1,2,3;2,4,3]);
            points = [.5,.2,1.2;.5,.2,.2];
            prepared = mdemat.common.geometry.SimplexPointLocator(mesh);
            bounded = mdemat.common.geometry.SimplexPointLocator(mesh,cacheBytes=0);
            first = prepared.locate(points,batchSize=1);
            second = bounded.locate(points,batchSize=1);
            test.verifyEqual(first,second);
            test.verifyEqual(first.PointIndices,[1,1,2]);
            test.verifyEqual(first.Cells,[1,2,1]);
            test.verifyEqual(first.ReferenceCoordinates,[.5,0,.2;.5,.5,.2],AbsTol=2e-15);
            test.verifyEqual(first.Offsets,[1,3,4,4]);
            test.verifyEqual(first.Outside,[false,false,true]);
        end

        function emptyQueriesAndOriginalBudgetsRemainExact(test)
            mesh = mdemat.data.mesh.Grid.uniform([0,1],3);
            locator = ReversedGridPointLocator(mesh);
            result = locator.locate(zeros(1,0));
            test.verifyEqual(result.PointIndices,zeros(1,0));
            test.verifyEqual(result.Cells,zeros(1,0));
            test.verifyEqual(result.ReferenceCoordinates,zeros(1,0));
            test.verifyEqual(result.Offsets,1);
            test.verifyEqual(result.Outside,false(1,0));
            test.verifyEqual(result.PointCount,0);
            test.verifyError(@()locator.locate(zeros(1,1000),maxBytes=128), ...
                'mdemat:geometry:PointLocationBudget');
            test.verifyEqual(locator.CandidateCalls,0);
            test.verifyEqual(locator.MappingCalls,0);
        end

        function subnormalGridSpacingsHaveFiniteCenterAndEndpointMaps(test)
            h=1e-310;
            tolerance=8*eps(h)/h+64*eps;
            meshes={mdemat.data.mesh.Grid.uniform([0,h],1),mdemat.data.mesh.Grid({[0,h]})};
            for k=1:numel(meshes)
                locator=mdemat.common.geometry.GridPointLocator(meshes{k});
                result=locator.locate([0,h/2,h],tolerance=0);
                test.verifyTrue(all(isfinite(result.ReferenceCoordinates),'all'));
                test.verifyEqual(result.Cells,[1,1,1]);
                test.verifyEqual(result.Offsets,1:4);
                test.verifyEqual(result.Outside,false(1,3));
                test.verifyEqual(result.ReferenceCoordinates,[-.5,0,.5],AbsTol=tolerance);
            end
            meshes={mdemat.data.mesh.Grid.uniform([0,2*h,-1,1],[2,1]), ...
                mdemat.data.mesh.Grid({[0,h,2*h],[-1,1]})};
            points=[0,h/2,h,1.5*h,2*h;-1,0,0,.25,1];
            for k=1:numel(meshes)
                locator=mdemat.common.geometry.GridPointLocator(meshes{k});
                result=locator.locate(points,tolerance=0);
                test.verifyTrue(all(isfinite(result.ReferenceCoordinates),'all'));
                test.verifyEqual(result.PointIndices,[1,2,3,3,4,5]);
                test.verifyEqual(result.Cells,[1,1,1,2,2,2]);
                test.verifyEqual(result.Offsets,[1,2,3,5,6,7]);
                test.verifyEqual(result.Outside,false(1,5));
                test.verifyEqual(result.ReferenceCoordinates(1,:),[-.5,0,.5,-.5,0,.5],AbsTol=tolerance);
                test.verifyEqual(result.ReferenceCoordinates(2,:),[-.5,0,0,0,.125,.5]);
            end
        end
    end
end
