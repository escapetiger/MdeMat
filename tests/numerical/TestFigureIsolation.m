classdef TestFigureIsolation < matlab.unittest.TestCase
    methods (Test)
        function automaticallyBoundSpatialFieldsEachOwnAFigure(test)
            scheme=FigureLayoutProbe();session=mdemat.utils.visual.Visualizer(visible="off");
            cleanup=onCleanup(@()session.finalize(force=true)); %#ok<NASGU>
            scheme.setObserver('visualizer',session);
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([2,4,-3,1],[2,2]), ...
                mdemat.common.fem.orthotopeExpansion(2,1,representation="nodal"));
            state=mdemat.custom.execution.SpatialState(space);
            state.setDof('U',space.fit(@(X)[1+X(1,:);2-X(2,:)]));
            state.setDof('V',space.fit(3));
            scheme.setObservation('plot',struct('Components',struct('U',[1,2],'V',1), ...
                'DatasetTypes',struct('NUMERIC','numeric'),'Modes',{{'2d'}},'PointsPerDimension',3));
            samples=mdemat.custom.execution.sampleObservation(scheme,state,[]);
            fixed=samples.NUMERIC;
            fixed.Type='fixed';
            scheme.setObservation('plot',struct('DatasetTypes',struct('NUMERIC','numeric','REFERENCE','fixed'), ...
                'FixedData',struct('REFERENCE',fixed)));
            scheme.show(state);
            test.verifyNumElements(session.Layouts,6);
            figures=gobjects(1,6);
            for k=1:numel(session.Layouts)
                spec=session.Layouts(k);figures(k)=session.getFigure(spec.Name);
                test.verifyEqual(spec.Size,[1,1]);test.verifyNumElements(spec.Panels,1);
                test.verifyNumElements(spec.Panels.DatasetIds,1);
                test.verifyNumElements(findall(figures(k),'Type','axes'),1);
                image=findall(figures(k),'Type','patch');test.verifyNumElements(image,1);
                test.verifyEqual(min(image.Vertices(:,1:2),[],1),[2,-3],AbsTol=2e-14);
                test.verifyEqual(max(image.Vertices(:,1:2),[],1),[4,1],AbsTol=2e-14);
            end
            test.verifyNumElements(unique(figures),6);
            % Changing accepted field values preserves every figure and axis.
            state.setDof('V',space.fit(4));scheme.show(state);
            for k=1:numel(session.Layouts)
                test.verifySameHandle(session.getFigure(session.Layouts(k).Name),figures(k));
                test.verifyNumElements(findall(figures(k),'Type','patch'),1);
            end
        end

        function surfaceAndDiagonalModesUseSeparateCompleteFigures(test)
            scheme=FigureLayoutProbe();session=mdemat.utils.visual.Visualizer(visible="off");
            cleanup=onCleanup(@()session.finalize(force=true)); %#ok<NASGU>
            scheme.setObserver('visualizer',session);
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,2,0,1],[2,2]), ...
                mdemat.common.fem.orthotopeExpansion(2,1,representation="nodal"));
            state=mdemat.custom.execution.SpatialState(space);state.setDof('U',space.fit(1));
            scheme.setObservation('plot',struct('Components',struct('U',1),'DatasetTypes',struct('NUMERIC','numeric'), ...
                'Modes',{{'2d','slice1d'}},'PointsPerDimension',2));
            scheme.show(state);
            test.verifyNumElements(session.Layouts,2);
            surface=session.Axes.profile1{1};diagonal=session.Axes.profile2{1};
            test.verifyNotEqual(ancestor(surface,'figure'),ancestor(diagonal,'figure'));
            image=findall(surface,'Type','patch');test.verifyNumElements(image,1);
            test.verifyEqual(min(image.Vertices(:,1:2),[],1),[0,0],AbsTol=eps);
            test.verifyEqual(max(image.Vertices(:,1:2),[],1),[2,1],AbsTol=eps);
            line=findall(diagonal,'Type','line');finite=isfinite(line.XData);
            test.verifyEqual([min(line.XData(finite)),max(line.XData(finite))],[-1,1]*sqrt(5)/2,AbsTol=2e-14);
        end

        function missingReferenceFieldsDoNotAllocateEmptyAutomaticFigures(test)
            scheme=FigureLayoutProbe();session=mdemat.utils.visual.Visualizer(visible="off");
            cleanup=onCleanup(@()session.finalize(force=true)); %#ok<NASGU>
            scheme.setObserver('visualizer',session);
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1,0,1],[2,2]), ...
                mdemat.common.fem.orthotopeExpansion(2,1,representation="nodal"));
            state=mdemat.custom.execution.SpatialState(space);
            state.setDof('U',space.fit(1));state.setDof('V',space.fit(3));
            scheme.setObservation('plot',struct('Components',struct('U',1,'V',1), ...
                'Exacts',struct('U',@(X)ones(1,size(X,2))), ...
                'DatasetTypes',struct('NUMERIC','numeric','EXACT','exact'), ...
                'Modes',{{'2d'}},'PointsPerDimension',2));
            samples=mdemat.custom.execution.sampleObservation(scheme,state,[]);
            test.verifyTrue(isfield(samples.EXACT.Data,'U'));
            test.verifyFalse(isfield(samples.EXACT.Data,'V'));
            scheme.show(state);
            test.verifyNumElements(session.Layouts,3);
            bindings=strings(1,numel(session.Layouts));
            for k=1:numel(session.Layouts)
                spec=session.Layouts(k);panel=spec.Panels;
                bindings(k)=string(panel.Field)+":"+panel.DatasetIds;
                test.verifyNumElements(findall(session.getFigure(spec.Name),'Type','patch'),1);
            end
            test.verifyEqual(sort(bindings),sort(["U:NUMERIC","U:EXACT","V:NUMERIC"]));
            % A fixed reference can also contain only selected components.
            reference=samples.EXACT;reference.Type='fixed';
            state.setDof('U',space.fit(@(X)[ones(1,size(X,2));2*ones(1,size(X,2))]));
            scheme.setObservation('plot',struct('Components',struct('U',[1,2],'V',1), ...
                'DatasetTypes',struct('NUMERIC','numeric','REFERENCE','fixed'), ...
                'FixedData',struct('REFERENCE',reference)));
            scheme.show(state);
            test.verifyNumElements(session.Layouts,4);
            for k=1:numel(session.Layouts)
                spec=session.Layouts(k);panel=spec.Panels;
                if panel.DatasetIds=="REFERENCE"
                    test.verifyEqual(string(panel.Field),"U");
                    test.verifyEqual(panel.ComponentId,1);
                end
                test.verifyNumElements(findall(session.getFigure(spec.Name),'Type','patch'),1);
            end
        end
    end
end
