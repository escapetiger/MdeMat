classdef TestRealtimePlotScheduling < matlab.unittest.TestCase
    methods (Test)
        function realtimeThrottlePrecedesSamplingAndKeepsFinalFrame(test)
            [slow,slowSession]=configured(1e-9);[every,everySession]=configured(Inf);
            a=onCleanup(@()slowSession.finalize(force=true));b=onCleanup(@()everySession.finalize(force=true)); %#ok<NASGU>
            space=makeSpace();state=slow.run(mdemat.custom.execution.SpatialState(space));
            reference=every.run(mdemat.custom.execution.SpatialState(space));
            test.verifyEqual(slow.SampleCount,2);
            test.verifyEqual(every.SampleCount,every.TDisc.Time.Count);
            test.verifyGreaterThan(every.SampleCount,2);
            test.verifyEqual(state.Dofs,reference.Dofs);
            axes=slowSession.Axes.profile1{1};
            test.verifyTrue(contains(string(axes.Parent.Title.String),'0.1'));
            test.verifyNumElements(findall(axes,'Tag','MdeMatMesh'),1);
        end
        function cachedDisplayRecordsCannotBeMutatedThroughReturnedValues(test)
            scheme=RealtimeSamplingProbe();space=makeSpace();
            [plan,mesh]=scheme.plotSampling(space,2,true);expected=plan.Coordinates;
            plan.Coordinates(:)=42;mesh.Coordinates(:)=42;
            [again,againMesh]=scheme.plotSampling(space,2,true);
            test.verifyEqual(again.Coordinates,expected);
            test.verifyLessThanOrEqual(max(againMesh.Coordinates,[],'all'),1);
            [more,none]=scheme.plotSampling(space,3,false);
            test.verifyEqual(size(more.Nodes,2),3);test.verifyEmpty(none);
        end
        function periodicRebindingRefreshesDisplayOnTheSameSpace(test)
            mesh=mdemat.data.mesh.Triangulation( ...
                [0,0;1,0;1,1;0,1],[1,2,3;1,3,4]);
            space=mdemat.common.fem.Space(mesh, ...
                mdemat.common.fem.lagrangeElement('triangle',1),conformity="L2");
            state=mdemat.custom.execution.SpatialState(space);
            state.setDof('U',ones(space.NGlobalDofs,1));
            scheme=RealtimeSamplingProbe();
            scheme.setObservation('plot',struct('PointsPerDimension',2, ...
                'Components',struct('U',1),'DatasetTypes',struct('NUMERIC','numeric')));
            originalVertices=mesh.VertexToVertexTables;
            originalFaces=mesh.FaceToFaceTable;boundary=mesh.Boundary;
            before=mdemat.custom.execution.sampleObservation(scheme,state,0);
            [oldPlan,oldMesh]=scheme.plotSampling(space,2,true);

            matching=mdemat.common.geometry.matchPeriodicFaces(mesh,[0,1,0,1],1e-12);
            mesh.setPeriodicity(matching);
            periodic=mdemat.custom.execution.sampleObservation(scheme,state,0);
            [plan,displayMesh]=scheme.plotSampling(space,2,true);
            test.verifyEqual(periodic.NUMERIC.Data.U.Values,before.NUMERIC.Data.U.Values,AbsTol=2e-14);
            freshPlan=mdemat.common.fem.interiorSamplingPlan(space,2);
            test.verifyEqual(plan.Identity,freshPlan.Identity);
            test.verifyNotEqual(plan.Identity,oldPlan.Identity);
            test.verifyEqual(plan.Identity.Mesh.data.periodicity,mesh.Periodicity);
            test.verifyEqual(displayMesh,oldMesh);

            % Changing only the saved definition must also refresh the plan.
            mesh.restorePeriodicity(mesh.VertexToVertexTables,mesh.FaceToFaceTable,boundary);
            unknown=mdemat.custom.execution.sampleObservation(scheme,state,0);
            [unknownPlan,~]=scheme.plotSampling(space,2,true);
            test.verifyEmpty(unknownPlan.Identity.Mesh.data.periodicity.Bounds);
            test.verifyEqual(unknown.NUMERIC.Data.U.Values,before.NUMERIC.Data.U.Values,AbsTol=2e-14);

            % Legacy maps can change while Bounds/Tolerance both stay empty.
            mesh.restorePeriodicity(originalVertices,originalFaces,boundary);
            plain=mdemat.custom.execution.sampleObservation(scheme,state,0);
            [plainPlan,~]=scheme.plotSampling(space,2,true);
            % restorePeriodicity normalizes an empty table list to 1-by-0;
            % the constructor's 0-by-0 cell is a different legal descriptor.
            % Compare all identity fields against the fresh current plan.
            freshPlain=mdemat.common.fem.interiorSamplingPlan(space,2);
            test.verifyEqual(plainPlan.Identity,freshPlain.Identity);
            test.verifyEqual(plainPlan.Coordinates,oldPlan.Coordinates);
            test.verifyEqual(plain.NUMERIC.Data.U.Values,before.NUMERIC.Data.U.Values,AbsTol=2e-14);
        end

        function observationOptionsAreValidatedAtTheirOwner(test)
            scheme=RealtimeSamplingProbe();
            test.verifyError(@()scheme.setObservation('plot',struct('MaxFrameRate',0)), ...
                'mdemat:execution:Scheme:InvalidObservation');
            test.verifyError(@()scheme.setObservation('plot',struct('ShowMesh',1)), ...
                'mdemat:execution:Scheme:InvalidObservation');
        end
        function finalizedObserverDoesNotSampleOrReopenFigures(test)
            [scheme,session]=configured(Inf);
            cleanup=onCleanup(@()session.finalize(force=true)); %#ok<NASGU>
            session.finalize(force=true);
            scheme.run(mdemat.custom.execution.SpatialState(makeSpace()));
            test.verifyEqual(scheme.SampleCount,0);
            test.verifyEmpty(fieldnames(session.FigureHandles));
            test.verifyEqual(session.Status,"finalized");
        end
    end
end
function [scheme,session]=configured(rate)
scheme=RealtimeSamplingProbe();session=mdemat.utils.visual.Visualizer(visible="off");
scheme.setObserver('visualizer',session);
scheme.setObservation('plot',struct('PointsPerDimension',2,'Components',struct('U',1), ...
    'DatasetTypes',struct('NUMERIC','numeric'),'Modes',{{'1d'}},'MaxFrameRate',rate));
end
function space=makeSpace()
space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2), ...
    mdemat.common.fem.orthotopeExpansion(1,1,representation="nodal"));
end
