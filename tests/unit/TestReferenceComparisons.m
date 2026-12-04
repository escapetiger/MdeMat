classdef TestReferenceComparisons < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % Actual references remain numerical data, with explicit clock/provenance.
    methods (Test)
        function actualOdeReferenceAccompaniesTheSavedTrajectoryAndPortableResult(test)
            prepare(test);
            result=protheroRobinsonExample(methods="Exrk4",lambda=-20, ...
                finalTime=.02,explicitStep=.01);
            p=mdemat.application.experiment.resultPresentation(result);
            view=p.Views(find([p.Views.Kind]=="trajectory",1));
            frame=mdemat.application.experiment.resultFrame(result,view);
            test.assertNumElements(frame.Data.References,1);reference=frame.Data.References;
            test.verifyEqual(reference.X(:),result.Details.times{1}(:));
            test.verifyEqual(reference.Y(:),exp(-reference.X(:)));test.verifyEqual(reference.Time,frame.Data.Time);
            test.verifyEqual(reference.Kind,"analytic");
            output=mdemat.application.experiment.plotResultView(result,view,visible="off");
            test.addTeardown(@()delete(output.Owner));
            numeric=findall(output.Figures,'Tag','MdeMatNumeric');exact=findall(output.Figures,'Tag','MdeMatReference');
            test.assertNumElements(numeric,1);test.assertNumElements(exact,1);
            test.verifyEqual(numeric.YData(:),result.Details.solutions{1}(:));
            test.verifyEqual(exact.YData(:),reference.Y(:));test.verifyEqual(exact.Color,[0,0,0]);
            test.verifyEqual(exact.LineStyle,'-');test.verifyEqual(exact.LineWidth,3);
            result.Details.ArbitraryCallback=@()error('mdemat:test:CallbackExecuted','Saved callbacks are not references.');
            restored=mdemat.application.experiment.restorePortableResult(mdemat.application.experiment.portableResult(result));
            plain=mdemat.application.experiment.resultFrame(restored,view);
            test.verifyEqual(plain.Data.References,frame.Data.References);
        end
        function actualHeatKeepsContinuousAndSemidiscreteReferencesDistinct(test)
            prepare(test);
            result=heatEquationExample(methods="Be",diffusivity=2, ...
                interiorPoints=6,finalTime=.002,implicitStep=.001);
            p=mdemat.application.experiment.resultPresentation(result);view=p.Views(find([p.Views.Kind]=="profile",1));
            data=mdemat.application.experiment.resultViewData(result,view);
            test.assertNumElements(data.References,2);
            continuous=data.References([data.References.Kind]=="analytic");
            semidiscrete=data.References([data.References.Kind]=="semidiscrete");
            test.verifyEqual(continuous.Y(:),exp(-2*pi^2*.002)*sin(pi*result.Details.x(:)));
            test.verifyEqual(semidiscrete.Y(:),result.Details.semiDiscreteExact(:));
            test.verifyEqual(continuous.Time,data.Time);test.verifyEqual(semidiscrete.Time,data.Time);
            output=mdemat.application.experiment.plotResultView(result,view,visible="off");
            test.addTeardown(@()delete(output.Owner));
            test.verifyNumElements(findall(output.Figures,'Tag','MdeMatReference'),2);
            test.verifyNumElements(findall(output.Figures,'Type','legend'),1);
        end
        function actualMultidimensionalReferenceUsesItsOwnPhysicalSamples(test)
            prepare(test);
            result=anisotropicEllipticExample(method="h1",resolution=2,degree=2);
            p=mdemat.application.experiment.resultPresentation(result);
            view=p.Views([p.Views.Kind]=="reference");test.assertNumElements(view,1);
            data=mdemat.application.experiment.resultViewData(result,view);
            x=data.Samples.Coordinates;
            test.verifyEqual(data.Samples.Values,1+sum(x.^2,1),'AbsTol',3e-13);
            test.verifyTrue(isempty(data.References));
            output=mdemat.application.experiment.plotResultView(result,view,visible="off");
            test.addTeardown(@()delete(output.Owner));
            patch=findall(output.Figures,'Type','patch','Tag','MdeMatReference');test.assertNumElements(patch,1);
            test.verifyEqual(patch.FaceVertexCData,data.Samples.Values(:));
            test.verifyEqual(patch.Vertices,data.Samples.Coordinates.');
        end
        function aSavedMultidimensionalTerminalReferenceUsesNoLiveSupplier(test)
            prepare(test);control=mdemat.common.execution.RunControl();
            scope=mdemat.common.execution.controlScope(control); %#ok<NASGU> Explicit producer lifetime.
            result=affineDiffusionExample(method="h1",resolution=2,finalTime=.002,dt=.001,plot=false);
            presentation=mdemat.application.experiment.resultPresentation(result);
            view=presentation.Views([presentation.Views.Kind]=="reference");test.assertNumElements(view,1);
            control.addVisualization('ReferenceSampler',struct('Fields',"U",'Label',"解析参考", ...
                'Kind',"analytic",'Sample',@forbiddenSavedReferenceCallback));
            frame=mdemat.application.experiment.captureReferenceFrame(result,view,sequence=7,maxPoints=2000);
            selected=result.Details.References(view.Index);test.verifyEqual(selected.Time,.002);
            test.verifyEqual(frame.Data.Samples,selected.Samples);test.verifyEqual(frame.Data.Time,.002);
            test.verifyEqual(frame.Sequence,7);test.verifyEqual(frame.ViewId,view.Id);
            test.verifyEmpty(frame.Data.References);test.verifyTrue(mdemat.utils.base.isPlainValue(frame));
            x=frame.Data.Samples.Coordinates;
            test.verifyEqual(frame.Data.Samples.Values,1+x(1,:)+x(2,:)+.002,'AbsTol',3e-13);
            test.verifyError(@()mdemat.application.experiment.captureReferenceFrame(result,view,maxPoints=2), ...
                'mdemat:experiment:PlotBudget');
            stale=result;stale.Details.References(view.Index).Time=.001;
            test.verifyError(@()mdemat.application.experiment.captureReferenceFrame(stale,view), ...
                'mdemat:experiment:ReferenceTime');
            test.verifyEmpty(control.ObservationErrors);
        end
        function actualSchemeUsesTheOriginalCliReferenceAndNumericStyle(test)
            prepare(test);
            result=transportStudy(dimension=1,resolution=2,degree=1,levels=1,plot=true, ...
                finalTime=.002,dt=.001,cfl=[],verbose=0);
            p=mdemat.application.experiment.resultPresentation(result);
            view=p.Views(find([p.Views.Kind]=="fem"&[p.Views.Field]=="U",1));
            output=mdemat.application.experiment.plotResultView(result,view,visible="off");
            test.addTeardown(@()delete(output.Owner));
            names=fieldnames(result.Visualization.Axes);axes=result.Visualization.Axes.(names{1});cli=axes{1};
            exact=findall(cli,'Type','line','DisplayName','REF');test.assertNumElements(exact,1);
            curves=findall(cli,'Type','line');curves=curves(~arrayfun(@(x)ismember(string(x.Tag),"MdeMatMesh")||string(x.DisplayName)=="REF",curves));
            test.assertNumElements(curves,1);
            numeric=findall(output.Figures,'Tag','MdeMatNumeric');reference=findall(output.Figures,'Tag','MdeMatReference');
            test.assertNumElements(numeric,1);test.assertNumElements(reference,1);
            for property=["Color","LineStyle","Marker","LineWidth"]
                test.verifyEqual(numeric.(property),curves.(property));test.verifyEqual(reference.(property),exact.(property));
            end
            test.verifyEqual(reference.XData(:),exact.XData(:));test.verifyEqual(reference.YData(:),exact.YData(:));
            record=mdemat.application.experiment.portableResult(result);
            restored=mdemat.application.experiment.restorePortableResult(record);
            data=mdemat.application.experiment.resultViewData(restored,view);
            test.verifyEqual(result.Details.AcceptedTime,.002,'AbsTol',eps);
            test.verifyEqual(data.Time,result.Details.AcceptedTime);
            test.verifyEqual(data.References.Label,"Analytic reference");
            test.verifyEmpty(restored.State.AcceptedTime); % The inspection record never recreates a runtime clock.
            test.verifyEqual(data.References,result.Details.References([result.Details.References.TargetViewId]==view.Id));
        end
        function producerTimeSurvivesWithoutReferencesOrExecutingSavedCallbacks(test)
            prepare(test);probe=ReferenceSamplerProbe();
            mesh=mdemat.data.mesh.Grid.uniform([0,1],2);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(1,1));
            state=mdemat.custom.execution.SpatialState(space);state.Dofs.U=space.fit(1);
            state.History.time=0; % Diagnostic time is deliberately older than the accepted clock.
            state.bindTimeSource(@()probe.clock());
            result=mdemat.common.execution.exampleResult("hyperbolic","clock","structured", ...
                state=state,solution=state.Dofs);
            original=result;snapshot=state.snapshot();
            result=mdemat.application.experiment.captureReferenceResult(result);
            test.verifyFalse(isfield(original.Details,'AcceptedTime'));
            test.verifyEqual(state.snapshot(),snapshot);
            test.verifyEqual(result.Details.AcceptedTime,.2);calls=probe.ClockCalls;
            record=mdemat.application.experiment.portableResult(result);
            restored=mdemat.application.experiment.restorePortableResult(record);
            test.verifyEqual(probe.ClockCalls,calls);test.verifyEmpty(restored.State.AcceptedTime);
            p=mdemat.application.experiment.resultPresentation(restored);
            view=p.Views(find([p.Views.Kind]=="fem"&[p.Views.Field]=="U",1));
            data=mdemat.application.experiment.resultViewData(restored,view);
            test.verifyEqual(data.Time,.2);test.verifyEmpty(data.References);
            test.verifyEqual(restored.State.History.time,0);test.verifyEqual(probe.ClockCalls,calls);
        end
        function liveReferenceSamplingIsOnDemandAndItsArtistsAreReused(test)
            prepare(test);probe=ReferenceSamplerProbe();[control,scope]=bindSource(probe); %#ok<ASGLU> Explicit run-scope lifetime.
            [result,view]=nodalResult(.1);pure=mdemat.application.experiment.resultFrame(result,view);
            test.verifyEqual(probe.Calls,0);test.verifyEmpty(pure.Data.References);
            first=mdemat.application.experiment.captureReferenceFrame(result,view);
            test.verifyEqual(probe.Calls,1);test.verifyEqual(first.Data.References.Time,.1);
            test.verifyEqual(first.Data.References.Samples.Values,1+[0,.4,1]+.1);
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(first,drawMode="flush");numeric=findall(plot.Figure,'Tag','MdeMatNumeric');reference=findall(plot.Figure,'Tag','MdeMatReference');
            [result,view]=nodalResult(.2);second=mdemat.application.experiment.captureReferenceFrame(result,view,previous=first);
            plot.update(second,drawMode="flush");
            test.verifyEqual(probe.Calls,2);test.verifyEqual(second.GeometryId,first.GeometryId);
            test.verifyEqual(findall(plot.Figure,'Tag','MdeMatNumeric'),numeric);
            test.verifyEqual(findall(plot.Figure,'Tag','MdeMatReference'),reference);
            test.verifyEqual(reference.YData(:),1+[0;.4;1]+.2);test.verifyEqual(plot.Statistics.GeometryBuilds,1);
            final=mdemat.application.experiment.captureReferenceResult(result);
            test.verifyTrue(mdemat.utils.base.isPlainValue(final.Details.References));
            test.verifyEqual(final.Details.References.Time,.2);
            test.verifyTrue(isfield(control.Visualization,'LastReference'));
        end
        function aReferenceMayHaveDifferentCoordinatesWithoutBeingInterpolated(test)
            prepare(test);[result,view]=nodalResult(.1);
            frame=mdemat.application.experiment.resultFrame(result,view);
            frame.Data.References=packet(view.Id,[0,.2,1],[2,3,5],.1,"numerical");
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(frame,drawMode="flush");reference=findall(plot.Figure,'Tag','MdeMatReference');
            test.verifyEqual(reference.XData(:),[0;.2;1]);test.verifyEqual(reference.YData(:),[2;3;5]);
            frame.Data.References.X=[0,.1,.6,1];frame.Data.References.Y=[2,2.5,4,5];
            plot.update(frame,drawMode="flush");
            test.verifyEqual(findall(plot.Figure,'Tag','MdeMatReference'),reference);
            test.verifyEqual(reference.XData(:),[0;.1;.6;1]);test.verifyEqual(reference.YData(:),[2;2.5;4;5]);
            test.verifyEqual(plot.Statistics.GeometryBuilds,1);
        end
        function invalidReferenceTimeCannotOverwriteTheAcceptedNumericalGraph(test)
            prepare(test);[result,view]=nodalResult(.1);frame=mdemat.application.experiment.resultFrame(result,view);
            frame.Data.References=packet(view.Id,[0,1],[1,2],.1,"analytic");
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(frame,drawMode="flush");numeric=findall(plot.Figure,'Tag','MdeMatNumeric');
            reference=findall(plot.Figure,'Tag','MdeMatReference');saved=numeric.YData;
            frame.Data.Samples.Values=99+frame.Data.Samples.Values;frame.Data.References.Time=.2;
            test.verifyError(@()plot.update(frame),'mdemat:experiment:ReferenceTime');
            test.verifyEqual(numeric.YData,saved);test.verifyEqual(findall(plot.Figure,'Tag','MdeMatReference'),reference);
        end
        function aFineReferenceRetainsItsOwnMeshAndOnlyRequestedPhysicalFields(test)
            prepare(test);
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.2,.6,1]}), ...
                mdemat.common.fem.orthotopeExpansion(1,1));
            velocity=mdemat.common.spm.hermiteSpace(1,4,temperature=1);
            state=mdemat.application.plasma.HermiteState(space,velocity);state.Coefs.T0=1;
            state.Dofs.D=[space.fit(@(x)1+x(1,:)),zeros(space.NGlobalDofs,3)];
            state.Dofs.P=space.fit(@(x)2-x(1,:));state.Dofs.E=space.fit(.1);state.bindTimeSource(@().25);
            [references,status]=mdematstudy.numericalReferenceSamples("plasma",state,"structured");
            test.verifyTrue(status.Available);test.verifyNumElements(references,3);
            test.verifyTrue(mdemat.utils.base.isPlainValue(references));
            density=references(contains([references.TargetViewId],":Density:"));test.assertNumElements(density,1);
            test.verifyEqual(density.Samples.Values,1+density.Samples.Coordinates(1,:),'AbsTol',4e-13);
            test.verifyEqual(density.Time,.25);test.verifyEqual(density.Kind,"numerical");
            test.verifyEqual(density.Label,"Fine-grid numerical reference · Density");
            test.verifyEqual(density.Samples.Mesh.Coordinates,[0,.2,.6,1]);
            test.verifyFalse(any(contains([references.TargetViewId],"Distribution")));
        end
        function aRealConvergenceStopKeepsTheBoundedTrajectoryWhenNativePlottingIsOff(test)
            prepare(test);
            request=mdemat.application.experiment.validateRequest("protheroRobinsonConvergenceStudy", ...
                struct('methods',"Exrk4",'lambda',-20,'plot',false,'finalTime',.01,'explicitSteps',.001));
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()delete(owner));
            listener=addlistener(owner,'Changed',@cancelAtReferenceBoundary);test.addTeardown(@()delete(listener));
            result=owner.run();test.assertEqual(owner.State,"PARTIAL");
            test.verifyEqual(numel(result.Solution.Times),2);
            test.verifyEqual(result.Solution.Times(end),owner.ObservationReport.Time);
            test.verifyEqual(result.Solution.ReferenceValues,exp(-result.Solution.Times));
            p=mdemat.application.experiment.resultPresentation(result);view=p.Views([p.Views.Kind]=="trajectory");
            test.assertNumElements(view,1);data=mdemat.application.experiment.resultViewData(result,view);
            test.verifyNumElements(data.References,1);test.verifyEqual(data.References.Time,data.Time);
            test.verifyTrue(all(diff(data.X)>0));test.verifyLessThanOrEqual(numel(data.X),2001);
            test.verifyEmpty(owner.ObservationErrors);
        end
        function actualRadiationUsesThePhysicalVelocityAndLabelsAngularQuadrature(test)
            args=namedargs2cell(exampleTestOptions("radiationConvergenceStudy",struct()));
            prepare(test);result=radiationConvergenceStudy(args{:});
            test.assertTrue(isfield(result.Details,'References'));
            references=result.Details.References;
            distribution=references(contains([references.TargetViewId],":Distribution:"));
            density=references(contains([references.TargetViewId],":Density:"));
            test.assertNumElements(distribution,1,'Only the original CLI F component is retained, not every angle.');
            test.assertNumElements(density,1);test.verifyEqual(distribution.Kind,"analytic");test.verifyEqual(density.Kind,"quadrature");
            X=distribution.Samples.Coordinates;t=distribution.Time;velocity=result.State.VRhsNodes(:,1);
            z=pi*sum(X,1);expected=exp(-.1*t)*(sin(z)-pi*sum(velocity)*cos(z))/(2*pi);
            test.verifyEqual(distribution.Samples.Values,expected,'AbsTol',4e-14);
            X=density.Samples.Coordinates;
            test.verifyEqual(density.Samples.Values,exp(-.1*density.Time)*sin(pi*sum(X,1)),'AbsTol',4e-14);
            test.verifyEqual(distribution.Time,result.State.AcceptedTime);test.verifyEqual(density.Time,distribution.Time);
            test.verifyTrue(mdemat.utils.base.isPlainValue(references));
        end
        function noExactTrajectoryIsInventedForVanDerPol(test)
            args=namedargs2cell(exampleTestOptions("vanDerPolExample",struct('methods',"Exrk4")));
            prepare(test);result=vanDerPolExample(args{:});
            p=mdemat.application.experiment.resultPresentation(result);view=p.Views(find([p.Views.Kind]=="trajectory",1));
            data=mdemat.application.experiment.resultViewData(result,view);test.verifyEmpty(data.References);
        end
    end
end

function prepare(test)
root=mdemat.utils.environment.toolboxRoot();previous=path;test.addTeardown(@()path(previous));
addpath(fullfile(root,'examples'),fullfile(root,'examples','ode'),fullfile(root,'examples','parabolic'), ...
    fullfile(root,'examples','elliptic'),fullfile(root,'examples','hyperbolic'),fullfile(root,'examples','plasma'), ...
    fullfile(root,'examples','radiation'));
addpath(fullfile(fileparts(mfilename('fullpath')),'fixtures','runtime'));
figures=findall(groot,'Type','figure');test.addTeardown(@()closeAdded(figures));
visible=get(groot,'DefaultFigureVisible');test.addTeardown(@()set(groot,'DefaultFigureVisible',visible));set(groot,'DefaultFigureVisible','off');
end
function closeAdded(before)
figures=findall(groot,'Type','figure');delete(setdiff(figures,before));
end
function [control,scope]=bindSource(probe)
control=mdemat.common.execution.RunControl();scope=mdemat.common.execution.controlScope(control);
control.addVisualization('ReferenceSampler',struct('Fields',"Values",'Label',"解析参考",'Kind',"analytic", ...
    'Sample',@(request)probe.sample(request)));
end
function [result,view]=nodalResult(time)
mesh=mdemat.data.mesh.Grid({[0,.4,1]});
result=mdemat.common.execution.exampleResult("parabolic","reference","structured", ...
    solution=struct('Grid',mesh,'Values',[1;2;3]+time,'Time',time));
p=mdemat.application.experiment.resultPresentation(result);view=p.Views(find([p.Views.Kind]=="fdm",1));
end
function reference=packet(target,x,y,time,kind)
reference=struct('Id',target+":reference",'Label',"已保存参考",'Kind',kind,'Time',time, ...
    'Samples',[],'X',x,'Y',y,'TargetViewId',target,'Style',struct(),'NumericStyle',struct());
end

function cancelAtReferenceBoundary(owner,~)
if owner.State=="RUNNING"&&isfield(owner.Progress,'Boundary')&& ...
        string(owner.Progress.Boundary.Kind)=="accepted"&&owner.Progress.AcceptedStep>0
    owner.cancel();
end
end

function value=forbiddenSavedReferenceCallback(~) %#ok<STOUT>
error('mdemat:test:SavedReferenceCallback','A saved terminal reference must not execute a live supplier.');
end
