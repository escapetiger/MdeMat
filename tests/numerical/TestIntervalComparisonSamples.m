classdef TestIntervalComparisonSamples < matlab.unittest.TestCase
    % Independent polynomial integration on nonnested DG interval partitions.
    methods (Test)
        function nonnestedPiecewiseQuadraticsUseEveryInterface(test)
            grid = mdemat.data.mesh.Grid.uniform([0,1],3);
            simplex = mdemat.data.mesh.Triangulation([0;.17;.63;1],[2,3;1,2;3,4]);
            element = mdemat.common.fem.lagrangeElement("interval",2,conformity="L2",nodeSet="gauss");
            first = mdemat.common.fem.Space(grid,element);
            second = mdemat.common.fem.Space(simplex,element);
            c = first.fit(@(x)[x.^2+(x>1/3);3+0*x]);
            d = second.fit(@(x)[2*x+2*(x>.63);1+0*x]);
            samples = mdemat.common.fem.intervalComparisonSamples(first,c,second,d,3);
            differences = reshape(samples.Fine,[],2)-reshape(samples.Coarse,[],2);
            actual = samples.Weights*(abs(differences).^2);
            breaks = unique([0,1/3,2/3,1,.17,.63]);
            expected = 0;
            for index = 1:numel(breaks)-1
                lo = breaks(index);hi = breaks(index+1);mid = (lo+hi)/2;
                constant = double(mid>1/3)-2*double(mid>.63);
                primitive = @(x)x.^5/5-x.^4+(4+2*constant)*x.^3/3-2*constant*x.^2+constant^2*x;
                expected = expected+primitive(hi)-primitive(lo);
            end
            test.verifyEqual(actual,[expected,4],'AbsTol',2e-12);
            test.verifyGreaterThan(samples.Weights,0);
            test.verifyEqual(sum(samples.Weights),1,'AbsTol',2e-15);
            test.verifyEqual(samples.Breaks,breaks);
            test.verifyEqual(samples.TracePolicy,"interior values on the joint interval partition");
        end

        function oneCellSimplexKeepsItsTwoEndpointColumns(test)
            grid = mdemat.data.mesh.Grid.uniform([0,1],1);
            simplex = mdemat.data.mesh.Triangulation([0;1],[1,2]);
            element = mdemat.common.fem.lagrangeElement("interval",2,conformity="L2",nodeSet="gauss");
            first = mdemat.common.fem.Space(grid,element);
            second = mdemat.common.fem.Space(simplex,element);
            samples = mdemat.common.fem.intervalComparisonSamples(first,first.fit(@(x)x.^2), ...
                second,second.fit(0),3);
            test.verifyEqual(samples.Weights*(reshape(samples.Fine,[],1).^2),1/5,'AbsTol',4e-14);
        end

        function periodicEndpointsDoNotChangePhysicalMeasure(test)
            firstMesh = mdemat.common.geometry.boxMesh([0,2*pi],4,type="unstructured",periodic=true,seed=2);
            secondMesh = mdemat.common.geometry.boxMesh([0,2*pi],6,type="unstructured",periodic=true,seed=7);
            element = mdemat.common.fem.lagrangeElement("interval",1,conformity="L2",nodeSet="gauss");
            first = mdemat.common.fem.Space(firstMesh,element);
            second = mdemat.common.fem.Space(secondMesh,element);
            samples = mdemat.common.fem.intervalComparisonSamples(first,first.fit(1),second,second.fit(1),2);
            test.verifyEqual(samples.Fine,samples.Coarse,'AbsTol',3e-14);
            test.verifyEqual(sum(samples.Weights),2*pi,'AbsTol',2e-14);
            test.verifyGreaterThan(samples.Coordinates,0);
            test.verifyLessThan(samples.Coordinates,2*pi);
        end
    end
end
