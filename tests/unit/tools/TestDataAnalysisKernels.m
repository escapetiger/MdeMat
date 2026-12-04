classdef TestDataAnalysisKernels < matlab.unittest.TestCase
    % Numerical oracles for the allocation-light data/analysis kernels.
    methods (Test)
        function ordinarySingleComplexFieldsRetainPhysicalNorms(test)
            reference = single([1+2i, -2i, 3; -1, 4, 9]);
            error = single([3+4i, 0, 999; 0, -2i, -999]);
            report = mdemat.utils.analyze.weightedError(reference+error, reference, [.2,.8,0]);
            test.verifyEqual(report.ComponentL1, [1;1.6], AbsTol=4*eps);
            test.verifyEqual(report.ComponentL2, [sqrt(5);sqrt(3.2)], AbsTol=4*eps);
            test.verifyEqual(report.ComponentLInf, [5;2]);
            test.verifyEqual(report.L2, sqrt(8.2), AbsTol=4*eps);
            test.verifyEqual(report.ReferenceL2, sqrt(17.2), AbsTol=4*eps);
            test.verifyEqual(report.RelativeL2, sqrt(8.2/17.2), AbsTol=4*eps);
        end

        function componentUnderflowFallsBackEvenBesideAnOrdinaryComponent(test)
            tiny = realmin*eps;
            values = [ones(1,8);tiny*ones(1,8)];
            report = mdemat.utils.analyze.weightedError(values, zeros(2,8), .25*ones(1,8));
            % Every tiny*weight and tiny*sqrt(weight) rounds to zero,
            % although the exact component aggregates remain representable.
            test.verifyEqual(report.ComponentL1, [2;2*tiny]);
            test.verifyEqual(report.ComponentL2, [sqrt(2);tiny]);
            test.verifyEqual(report.ComponentLInf, [1;tiny]);
            reference = mdemat.utils.analyze.weightedError(zeros(1,8),tiny*ones(1,8),.25*ones(1,8));
            test.verifyEqual(reference.ReferenceL2,tiny);
            test.verifyEqual(reference.RelativeL2,1);
            test.verifyTrue(reference.RelativeDefined);
        end

        function overflowingComplexDifferenceHasRepresentableWeightedNorms(test)
            a = complex(realmax,realmax);
            report = mdemat.utils.analyze.weightedError([a,7],[complex(-realmax,-realmax),7],[1e-300,0]);
            test.verifyEqual(report.L1, 2*sqrt(2)*(realmax*1e-300), RelTol=4e-13);
            test.verifyEqual(report.L2, 2*sqrt(2)*(realmax*1e-150), RelTol=4e-13);
            test.verifyTrue(isinf(report.LInf));
            test.verifyEqual(report.RelativeL2,2,RelTol=4e-13);
            test.verifyFalse(report.FiniteNorms);
        end

        function productGraphPreservesOrderedIdentitiesAndNumericStorage(test)
            vertices = {single([-2;4]),single([1;3;8]),single(5)};
            edges = {[2,1;1,1;2,1],[3,1;1,2],zeros(0,2)};
            graph = mdemat.data.mesh.SeparableGraph(vertices,edges).full();
            test.verifyClass(graph.Vertices,'single');
            test.verifyEqual(graph.Vertices,single([-2,1,5;4,1,5;-2,3,5;4,3,5;-2,8,5;4,8,5]));
            test.verifyEqual(graph.Edges,[2,1;4,3;6,5;1,1;3,3;5,5;2,1;4,3;6,5;5,1;6,2;1,3;2,4]);
            % Small integer factor IDs must not saturate global vertex IDs.
            integerGraph = mdemat.data.mesh.SeparableGraph({(1:20).',(1:20).'}, ...
                {uint8([1,20]),uint8([1,20])}).full();
            test.verifyEqual(integerGraph.Edges(20,:),[381,400]);
            test.verifyEqual(integerGraph.Edges(40,:),[20,400]);
        end

        function simplexLengthUsesActualEdgesInEveryDimension(test)
            % Exhaustive physical-vertex pairs are an independent oracle;
            % the two shared cells intentionally repeat their common edges.
            geometries = { ...
                {[0;2;3],[1,2;2,3]}, ...
                {[0,0;2,0;0,1;2,1],[1,2,3;2,4,3]}, ...
                {[0,0,0;2,0,0;0,1,0;0,0,3;1,1,1],[1,2,3,4;2,3,4,5]}};
            for dimension=1:3
                input=geometries{dimension};
                mesh=mdemat.data.mesh.Triangulation(input{:});
                lengths=[];
                for cell=1:size(input{2},1)
                    points=input{1}(input{2}(cell,:),:);
                    for first=1:dimension
                        for second=first+1:dimension+1
                            lengths(end+1)=norm(points(first,:)-points(second,:),2); %#ok<AGROW>
                        end
                    end
                end
                test.verifyEqual(mesh.computeMeasure(),min(lengths),AbsTol=4*eps);
            end
        end

        function columnProductsKeepNativeKronPromotionAndOrdering(test)
            a=[1+2i,2-3i,-1;4,5+1i,7];b=[2,3,4;5-1i,6,7;1,2i,3];
            samples={{a,b},{single(a),b},{a,single(b)}, ...
                {zeros(2,0),complex(zeros(3,0))},{zeros(0,3),b}, ...
                {sparse(a),b},{a,sparse(b)}, ...
                {logical([1,0,1;0,1,1]),logical([0,1,0])}, ...
                {uint8([1,2,3;4,5,6]),uint8([2,3,4])}};
            for sample=samples
                factors=sample{1};left=factors{1};right=factors{2};
                prototype=kron(zeros(1,'like',left),zeros(1,'like',right));
                expected=zeros(size(left,1)*size(right,1),size(left,2),'like',prototype);
                for column=1:size(left,2),expected(:,column)=kron(left(:,column),right(:,column));end
                actual=mdemat.utils.array.khatrirao(factors);
                test.verifyEqual(actual,expected);
                test.verifyClass(actual,class(expected));
                test.verifyEqual(issparse(actual),issparse(expected));
            end
        end
    end
end
