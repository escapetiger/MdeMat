classdef TestGridAffineConstruction < matlab.unittest.TestCase
    % Affine metadata retains public geometry and conservative node validity.
    methods (Test)
        function resolvedAxesMatchTheAffineDefinition(test)
            cases = {[-2,3],7; [-2,3,1,4],[5,7]; ...
                [-2,3,1,4,-4,-1],[5,3,4]};
            for k = 1:size(cases,1)
                bounds = cases{k,1}; resolution = cases{k,2};
                mesh = mdemat.data.mesh.Grid.uniform(bounds,resolution);
                lower = bounds(1:2:end); upper = bounds(2:2:end);
                spacing = (upper-lower)./resolution;
                vertices = cell(1,numel(resolution));
                centroids = vertices; spacings = vertices;
                for axis = 1:numel(resolution)
                    vertices{axis} = lower(axis)+(0:resolution(axis))*spacing(axis);
                    vertices{axis}([1,end]) = [lower(axis),upper(axis)];
                    centroids{axis} = lower(axis)+((0:resolution(axis)-1)+0.5)*spacing(axis);
                    spacings{axis} = repmat(spacing(axis),1,resolution(axis));
                end
                test.verifyTrue(mesh.IsUniform);
                test.verifyEqual(mesh.Vertices,vertices);
                test.verifyEqual(mesh.Centroids,centroids);
                test.verifyEqual(mesh.Spacings,spacings);
                test.verifyEqual(mesh.Indexer.Shape,resolution);
                test.verifyEqual(mesh.computeMeasure(),min(spacing));
                verifySelectedGeometry(test,mesh,bounds,resolution, ...
                    [mesh.NElements;1;ceil(mesh.NElements/2);mesh.NElements]);
            end
        end

        function largeAxesSupportSelectedGeometryWithoutExpansion(test)
            cases = {[-2,3],1e7; [-1,2,3,5,-2,2],[1e7,3,2]};
            for k = 1:size(cases,1)
                bounds = cases{k,1}; resolution = cases{k,2};
                mesh = mdemat.data.mesh.Grid.uniform(bounds,resolution);
                test.verifyEqual(mesh.NElements,prod(resolution));
                test.verifyEqual(mesh.Resolution,resolution);
                test.verifyEqual(mesh.NVertices,prod(resolution+1));
                verifySelectedGeometry(test,mesh,bounds,resolution, ...
                    [mesh.NElements;1;mesh.NElements-1;1]);
                spacing = (bounds(2:2:end)-bounds(1:2:end))./resolution;
                test.verifyEqual(mesh.computeMeasure(),min(spacing));
            end
        end

        function nearUlpAndSubnormalAxesRetainFullValidation(test)
            lower = 1e15;
            mesh = mdemat.data.mesh.Grid.uniform([lower,lower+1],8);
            test.verifyEqual(mesh.Vertices,{lower+(0:8)/8});
            test.verifyEqual(mesh.computeMeasure(),1/8);
            test.verifyError(@()mdemat.data.mesh.Grid.uniform([lower,lower+1],9), ...
                'MdeMat:Grid:InvalidVertices');
            lower = 2^53;
            mesh = mdemat.data.mesh.Grid.uniform([lower,lower+4],2);
            test.verifyEqual(mesh.Vertices,{lower+[0,2,4]});
            test.verifyError(@()mdemat.data.mesh.Grid.uniform([lower,lower+4],3), ...
                'MdeMat:Grid:InvalidVertices');
            unit = eps(0);
            mesh = mdemat.data.mesh.Grid.uniform([0,4*unit],4);
            test.verifyEqual(mesh.Vertices,{(0:4)*unit});
            test.verifyEqual(mesh.computeMeasure(),unit);
            test.verifyError(@()mdemat.data.mesh.Grid.uniform([0,4*unit],5), ...
                'MdeMat:Grid:InvalidVertices');
        end

        function explicitAxesKeepTheirActualMinimumSpacing(test)
            axes = {[-3,-2.75,-1,4],[2,2.125,3]};
            mesh = mdemat.data.mesh.Grid(axes);
            test.verifyFalse(mesh.IsUniform);
            test.verifyEqual(mesh.computeMeasure(),1/8);
            test.verifyEqual(mesh.Vertices,axes);
            singleBounds = single([-2,3]);
            converted = mdemat.data.mesh.Grid.uniform(singleBounds,7);
            expected = double(singleBounds(1))+(0:7)*(5/7);
            expected([1,end]) = double(singleBounds);
            test.verifyEqual(converted.Vertices,{expected});
            test.verifyClass(converted.Vertices{1},'double');
        end

        function explicitEmptySelectionsRetainTheirShapes(test)
            mesh = mdemat.data.mesh.Grid.uniform([0,1,-2,3,-1,4],[7,5,3]);
            test.verifyEqual(mesh.collocate(zeros(3,4),[]),zeros(3,0));
            test.verifyEqual(mesh.collocate(zeros(3,0),[1,1]),zeros(3,0));
            test.verifyEqual(mesh.computeElementJacobians([]),zeros(3,3,0));
            test.verifyEqual(mesh.computeElementInverseJacobians([]),zeros(3,3,0));
            test.verifyEqual(mesh.computeElementJacobianDeterminants([]),zeros(0,1));
            test.verifyEqual(mesh.computeFaceJacobianDeterminants([],2),zeros(0,1));
        end

        function invalidInputsKeepTheirOriginalDiagnostics(test)
            factory = @mdemat.data.mesh.Grid.uniform;
            test.verifyError(@()factory(int32([0,1]),3),'mdemat:data:mesh:Grid:InvalidBounds');
            test.verifyError(@()factory([0,1],0),'mdemat:data:mesh:Grid:InvalidResolution');
            test.verifyError(@()factory([0,1],1e7+1),'mdemat:data:mesh:Grid:InvalidResolution');
            test.verifyError(@()factory([0,1,0,1],3),'mdemat:data:mesh:Grid:InvalidResolution');
            test.verifyError(@()factory([0,1,0,1,0,1],[1e7,1e7,1e7]), ...
                'mdemat:data:mesh:Grid:Capacity');
            test.verifyError(@()factory([-realmax,realmax],3),'mdemat:data:mesh:Grid:InvalidBounds');
        end
    end
end

function verifySelectedGeometry(test,mesh,bounds,resolution,ids)
d = numel(resolution); count = numel(ids);
lower = bounds(1:2:end); upper = bounds(2:2:end); spacing = (upper-lower)./resolution;
subscripts = cell(1,d);
shape = resolution;
if d==1,shape=[shape,1];end
[subscripts{:}] = ind2sub(shape,ids);
reference = [-ones(d,1)/2,zeros(d,1),ones(d,1)/2,reshape(linspace(-.4,.4,4*d),d,4)];
expected = zeros(d,size(reference,2),count);
for cellId = 1:count
    for axis = 1:d
        center = lower(axis)+(subscripts{axis}(cellId)-0.5)*spacing(axis);
        expected(axis,:,cellId) = center+spacing(axis)*reference(axis,:);
    end
end
tolerance = 4*eps(max([1,abs(bounds)]));
test.verifyEqual(mesh.collocate(reference,ids),reshape(expected,d,[]),AbsTol=tolerance);
test.verifyEqual(mesh.computeElementJacobians(ids),repmat(diag(spacing),1,1,count));
test.verifyEqual(mesh.computeElementInverseJacobians(ids),repmat(diag(1./spacing),1,1,count));
test.verifyEqual(mesh.computeElementJacobianDeterminants(ids),repmat(prod(spacing),count,1));
for face = 1:2*d
    tangent = spacing; tangent(ceil(face/2)) = [];
    test.verifyEqual(mesh.computeFaceJacobianDeterminants(ids,face),repmat(prod(tangent),count,1));
end
end
