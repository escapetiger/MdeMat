classdef TestSpatialAssessment < matlab.unittest.TestCase
    methods (Test)
        function physicalNormsIncludeNonuniformJacobianAndAllComponents(test)
            mesh = mdemat.data.mesh.Grid({[-1,-0.7,0.2,2]});
            space = mdemat.common.fem.Space(mesh, ...
                mdemat.common.fem.orthotopeExpansion(1, 2));
            plan = mdemat.common.fem.samplingPlan(space,8);
            reference = [plan.Coordinates;plan.Coordinates.^2];
            measured = mdemat.utils.analyze.weightedError( ...
                reference+[1;-2],reference,plan.Weights);
            test.verifyEqual([measured.ComponentL1,measured.ComponentL2,measured.ComponentLInf].', ...
                [3,6;sqrt(3),2*sqrt(3);1,2],AbsTol=2e-13);
            test.verifyFalse(any(structfun(@isobject,plan)));
        end

        function nestedComparisonAlignsActualFineAndCoarseCoordinates(test)
            for dimensions = 1:3
                coarse = makeSpace(dimensions,2);
                for ratio = [1,2,3]
                    fine = makeSpace(dimensions,2*ratio);
                    plan = mdemat.common.fem.nestedSamplingPlan(fine,coarse,3);
                    polynomial = @(x) [sum(x.^2,1);sum(x,1)];
                    C = coarse.fit(polynomial);
                    F = fine.fit(@(x) polynomial(x)+[0.5;-0.75]);
                    fineValues = fine.eval(plan.FineNodes,F(plan.FineDofIndices,:)).';
                    coarseValues = coarse.eval(plan.CoarseNodes,C).';
                    actualFine = fine.Mesh.collocate(plan.FineNodes,plan.FineElementIndices);
                    test.verifyEqual(actualFine,plan.Coordinates,AbsTol=2e-14);
                    measured = mdemat.utils.analyze.weightedError(fineValues,coarseValues,plan.Weights);
                    test.verifyEqual([measured.ComponentL1,measured.ComponentL2,measured.ComponentLInf].', ...
                        repmat([0.5,0.75],3,1),AbsTol=5e-12);
                end
            end
        end

        function explicitObservationsRetainComponentIdentityAndRates(test)
            observations = struct([]);
            for level = 1:3
                count = 2^level;
                space = makeSpace(1,count);
                plan = mdemat.common.fem.samplingPlan(space,8);
                coefficients = space.fit(@(x) [ones(1,size(x,2));2*ones(1,size(x,2))]/count^2);
                values = mdemat.common.fem.sampleField(space,coefficients,plan);
                report = mdemat.utils.analyze.weightedError(values,zeros(size(values)),plan.Weights);
                for component = 1:2
                    item = observation(1/count,component,report.ComponentL2(component));
                    if isempty(observations), observations = item;
                    else, observations(end+1) = item; end
                end
            end
            summaries = mdemat.utils.analyze.summarizeConvergence(observations);
            test.verifyEqual(summaries(1).Errors,(1./[2;4;8]).^2,AbsTol=1e-14);
            test.verifyEqual(summaries(2).Errors,2*summaries(1).Errors,AbsTol=1e-14);
            test.verifyEqual(summaries(1).LocalRates,[2;2],AbsTol=2e-13);
            test.verifyEqual(summaries(2).Identity.ComponentIds,2);
        end

        function sequenceAndGlobalNormsAreDifferentMathematicalQuestions(test)
            report = mdemat.utils.analyze.weightedError([1,0;0,1],zeros(2),[0.5,0.5]);
            test.verifyEqual(report.L1,1);
            test.verifyEqual(norm(report.ComponentL1),1/sqrt(2),AbsTol=4*eps);
            test.verifyEqual(report.LInf,1);
            test.verifyEqual(norm(report.ComponentLInf),sqrt(2),AbsTol=4*eps);
            item = observation(0.5,[2,4],norm(report.ComponentL2));
            item.ComponentNorm = 'sequence';
            summary = mdemat.utils.analyze.summarizeConvergence(item);
            test.verifyEqual(summary.Identity.ComponentIds,[2,4]);
            item.SpatialNorm = 'TYPO';
            test.verifyError(@() mdemat.utils.analyze.summarizeConvergence(item), ...
                'mdemat:analysis:InvalidObservation');
        end

        function mismatchedMeshesAndAxisCountsFailClearly(test)
            coarse = makeSpace(2,2);
            test.verifyError(@() mdemat.common.fem.samplingPlan(coarse,[2,3,4]), ...
                'mdemat:analysis:InvalidSampling');
            fine = makeSpace(2,3);
            test.verifyError(@() mdemat.common.fem.nestedSamplingPlan(fine,coarse,2), ...
                'mdemat:analysis:NonNestedMesh');
        end

        function rowAndColumnBoundsConstructTheSameNestedPlan(test)
            coarse = makeSpace(2,2);
            fine = makeSpace(2,4);
            bounds = [-0.5,0.5,-0.5,0.5];
            fine = withReferenceBounds(fine,bounds);
            coarse = withReferenceBounds(coarse,bounds);
            rowPlan = mdemat.common.fem.nestedSamplingPlan(fine,coarse,[2,3]);
            fine = withReferenceBounds(fine,bounds.');
            coarse = withReferenceBounds(coarse,bounds.');
            columnPlan = mdemat.common.fem.nestedSamplingPlan(fine,coarse,[2,3]);
            test.verifyNotEqual(rowPlan.FinePlan.Identity.SpaceId,columnPlan.FinePlan.Identity.SpaceId);
            rowPlan.FinePlan=rmfield(rowPlan.FinePlan,'Identity');rowPlan.CoarsePlan=rmfield(rowPlan.CoarsePlan,'Identity');
            columnPlan.FinePlan=rmfield(columnPlan.FinePlan,'Identity');columnPlan.CoarsePlan=rmfield(columnPlan.CoarsePlan,'Identity');
            test.verifyEqual(rowPlan,columnPlan);
        end
    end
end

function space = makeSpace(dimensions,count)
space = mdemat.common.fem.Space( ...
    mdemat.data.mesh.Grid.uniform(repmat([0,1],1,dimensions),count*ones(1,dimensions)), ...
    mdemat.common.fem.orthotopeExpansion(dimensions, 2));
end

function item = observation(scale,components,value)
item = struct('Scale',scale,'Field','U','ComponentIds',components,'SpatialNorm','L2', ...
    'ComponentNorm','none','Comparison','exact','Reference','analytic zero','Error',value);
end

function rebuilt = withReferenceBounds(space,bounds)
old = space.Element;
element = mdemat.common.fem.Element(mdemat.data.geometry.Orthotope(bounds), ...
    old.Basis,old.Volume.copy(),arrayfun(@(rule) rule.copy(),old.Flux),representation=old.RepresentationType,mass=old.Mass,design=old.Design);
rebuilt = mdemat.common.fem.Space(space.Mesh,element);
end
