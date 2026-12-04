classdef TestScientificResults < matlab.unittest.TestCase
    % Scientific views preserve physical quantities and discard no numerics.
    properties(TestParameter)
        AngularModes={2,8}
        HermiteModes={4,8}
    end
    methods (Test)
        function accuracyUsesItsRefinementAxisAndNeverConnectsDifferentMethods(test)
            H=[.5;.25;.5;.25];Dt=.01*ones(4,1);Time=ones(4,1);
            Dofs=[8;16;8;16];Method=["A";"A";"B";"B"];L2=[.2;.05;.1;.025];
            source=table(H,Dt,Time,Dofs,Method,L2);source.Properties.UserData=struct('Mode',"space");
            result=mdemat.common.execution.exampleResult("parabolic","space","structured", ...
                tables=struct('Accuracy',source,'Configuration',table(1,'VariableNames',{'InternalCounter'})));
            presentation=mdemat.application.experiment.resultPresentation(result);
            views=presentation.Views;test.verifyNumElements(views,2);
            test.verifyEqual([views.X],["H","H"]);test.verifyEqual([views.Y],["L2","L2"]);
            test.verifyEqual([views.Scale],["loglog","loglog"]);
            test.verifyNumElements(unique(string({views.Id})),2);
            first=mdemat.application.experiment.resultViewData(result,views(1));
            second=mdemat.application.experiment.resultViewData(result,views(2));
            test.verifyEqual(first.X,[.5;.25]);test.verifyEqual(first.Y,[.2;.05]);
            test.verifyEqual(second.Y,[.1;.025]);test.verifyEqual(result.Tables.Accuracy,source);
            test.verifyEqual(string({presentation.Tables.Id}),"Accuracy");
        end
        function timeAccuracyUsesDtWhenPhysicalTimeAndSpaceAreFixed(test)
            tab=table(ones(3,1),.25*ones(3,1),[.1;.05;.025],[.01;.0025;.000625], ...
                'VariableNames',{'Time','H','Dt','L2'});
            tab.Properties.UserData=struct('Mode',"time",'RateAxis',"dt");
            result=mdemat.common.execution.exampleResult("ode","time","notApplicable",tables=struct('Accuracy',tab));
            presentation=mdemat.application.experiment.resultPresentation(result);view=presentation.Views(1);
            test.verifyEqual(view.X,"Dt");test.verifyEqual(view.Scale,"loglog");
            data=mdemat.application.experiment.resultViewData(result,view);test.verifyEqual(data.X,tab.Dt);
        end
        function actualProtheroFinalErrorColumnsRemainAccuracyMeasurements(test)
            tab=table(["Be";"Exrk4"],[.9;1.1],[.1;.01],[.2;.02],[.03;.003], ...
                'VariableNames',{'Method','FinalValue','AbsoluteError','RelativeError','ErrorNorm'});
            result=mdemat.common.execution.exampleResult("ode","trajectory","notApplicable", ...
                tables=struct('FinalError',tab));
            report=mdemat.application.experiment.scientificReport(result);
            test.verifyTrue(isfield(report.Accuracy,'FinalError'));
            test.verifyFalse(isfield(report.Diagnostics,'FinalError'));
            test.verifyEqual(report.Accuracy.FinalError.Columns.AbsoluteError,tab.AbsoluteError);
            presentation=mdemat.application.experiment.resultPresentation(result);
            test.verifyEqual(unique([presentation.Views.Y]),["AbsoluteError","ErrorNorm","RelativeError"]);
            test.verifyFalse(any([presentation.Views.Y]=="FinalValue"));
        end
        function acceptedAndCompletedOdeStorageShareTheActualMethodViewIdentity(test)
            times=[0,.1,.2];values=[1,2,3;4,5,6];
            live=mdemat.common.execution.exampleResult("ode","trajectory","notApplicable", ...
                solution=struct('U',values(:,end),'Time',times(end),'Method',"Sdirk2", ...
                'Times',times,'Trajectory',values));
            final=mdemat.common.execution.exampleResult("ode","trajectory","notApplicable", ...
                details=struct('times',{{times}},'solutions',{{values}},'names',{{'Sdirk2'}}));
            first=mdemat.application.experiment.resultPresentation(live);
            second=mdemat.application.experiment.resultPresentation(final);
            test.verifyEqual(string({first.Views.Id}),string({second.Views.Id}));
            phase=first.Views([first.Views.Kind]=="phase");test.assertNumElements(phase,1);
            data=mdemat.application.experiment.resultViewData(live,phase);
            test.verifyEqual(data.X,values(1,:));test.verifyEqual(data.Y,values(2,:));test.verifyEqual(data.Time,times(end));
            continued=second.Views([second.Views.Kind]=="phase");
            last=mdemat.application.experiment.resultViewData(final,continued);
            test.verifyEqual(last.Time,data.Time);test.verifyEqual(last.X,data.X);test.verifyEqual(last.Y,data.Y);
        end
        function allFourVelocitiesAndTheUnnormalizedWeightedDensityAreAvailable(test)
            mesh=mdemat.data.mesh.Grid({[0,.2,1],[0,.6,1]});
            element=mdemat.common.fem.lagrangeElement("quadrilateral",1,conformity="L2");
            space=mdemat.common.fem.Space(mesh,element);coefficients=zeros(space.NGlobalDofs,4);
            for k=1:4,coefficients(:,k)=space.fit(@(x)k+x(1,:)+2*x(2,:));end
            velocities=[1,-1,1,-1;2,2,-2,-2];weights=.5*ones(4,1);
            result=mdemat.common.execution.exampleResult("hyperbolic","reflection","structured", ...
                solution=struct('Space',space,'U',coefficients,'Velocity',velocities,'VelocityWeights',weights,'Time',.2));
            presentation=mdemat.application.experiment.resultPresentation(result);views=presentation.Views;
            raw=views([views.Kind]=="fem"&[views.Transform]=="value");
            test.verifyEqual([raw.Component],1:4);
            density=views([views.Transform]=="weightedSum");test.verifyNumElements(density,1);
            test.verifyEqual(presentation.DefaultViews(1),density.Id);
            data=mdemat.application.experiment.resultViewData(result,density);x=data.Samples.Coordinates;
            test.verifyEqual(data.Samples.Values,5+2*x(1,:)+4*x(2,:),'AbsTol',3e-12);
            fourth=mdemat.application.experiment.resultViewData(result,raw(4));
            test.verifyEqual(fourth.Samples.Values,4+x(1,:)+2*x(2,:),'AbsTol',3e-12);
            result.Tables.Accuracy=table([.5;.25],[.1;.01],'VariableNames',{'H','L2'});
            changed=mdemat.application.experiment.resultPresentation(result);
            test.verifyEqual(changed.DefaultViews(1),density.Id);
            test.verifyEqual(result.Solution.U,coefficients);
        end
        function highOrderDisplayResolvesTheActualDegreeWithinItsBudget(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],2);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(1,5));
            coefficients=space.fit(@(x)x(1,:).^5);
            result=mdemat.common.execution.exampleResult("elliptic","highorder","structured", ...
                solution=struct('Space',space,'U',coefficients));
            p=mdemat.application.experiment.resultPresentation(result);view=p.Views(1);
            data=mdemat.application.experiment.resultViewData(result,view);
            test.verifyEqual(size(data.Samples.Coordinates,2),2*(5+2));
            test.verifyEqual(data.Samples.Values,data.Samples.Coordinates.^5,'AbsTol',4e-12);
            coarse=mdemat.application.experiment.resultViewData(result,view,maxPoints=4);
            test.verifyEqual(size(coarse.Samples.Coordinates,2),4);
            test.verifyEqual(coarse.Samples.Values,coarse.Samples.Coordinates.^5,'AbsTol',4e-12);
        end
        function retainedDisplayMetadataIsValidatedAndCoarsensOnlyInsideCells(test)
            mesh=mdemat.data.mesh.Grid({[0,.2,1],[0,.6,1]});
            space=mdemat.common.fem.Space(mesh, ...
                mdemat.common.fem.lagrangeElement("quadrilateral",1,conformity="L2"));
            coefficients=space.fit(@(x)x(1,:)+2*x(2,:));
            result=mdemat.common.execution.exampleResult("elliptic","sampling","structured", ...
                solution=struct('Space',space,'U',coefficients), ...
                details=struct('DisplayResolution',[3,5]));
            p=mdemat.application.experiment.resultPresentation(result);view=p.Views(1);
            plan=mdemat.common.fem.interiorSamplingPlan(space,[3,5],closedCells=true);
            data=mdemat.application.experiment.resultViewData(result,view);
            test.verifyEqual(data.Samples.Coordinates,plan.Coordinates);
            test.verifyEqual(data.Samples.Values,plan.Coordinates(1,:)+2*plan.Coordinates(2,:),'AbsTol',4e-12);
            result.Visualization=struct('DisplayResolution',[4,2]);
            result.Details.DisplayResolution=0;
            fallback=mdemat.application.experiment.resultViewData(result,view);
            plan=mdemat.common.fem.interiorSamplingPlan(space,[4,2],closedCells=true);
            test.verifyEqual(fallback.Samples.Coordinates,plan.Coordinates);
            result.Details.DisplayResolution=[3,5,7];
            test.verifyError(@()mdemat.application.experiment.resultViewData(result,view), ...
                'mdemat:experiment:DisplayResolution');
            result.Details.DisplayResolution=2.5;
            test.verifyError(@()mdemat.application.experiment.resultViewData(result,view), ...
                'mdemat:experiment:DisplayResolution');
            result.Details.DisplayResolution=[3,5];
            bounded=mdemat.application.experiment.resultViewData(result,view,maxPoints=4*space.NMeshElements);
            test.verifyEqual(size(bounded.Samples.Coordinates,2),4*space.NMeshElements);
            test.verifyEqual(bounded.Samples.Values, ...
                bounded.Samples.Coordinates(1,:)+2*bounded.Samples.Coordinates(2,:),'AbsTol',4e-12);
            endpoints=mdemat.common.fem.interiorSamplingPlan(space,2,closedCells=true);
            test.verifyEqual(bounded.Samples.Coordinates,endpoints.Coordinates);
            test.verifyEqual(bounded.Samples.Connectivity,endpoints.Connectivity);
            test.verifyEqual(result.Solution.U,coefficients);
        end
        function uniformDisplayCountsUseTheLargestCompleteTensorGrid(test)
            mesh=mdemat.data.mesh.Grid({[0,.2,1],[0,.6,1]});
            space=mdemat.common.fem.Space(mesh, ...
                mdemat.common.fem.lagrangeElement("quadrilateral",1,conformity="L2"));
            coefficients=space.fit(@(x)x(1,:)+2*x(2,:));
            result=mdemat.common.execution.exampleResult("elliptic","sampling","structured", ...
                solution=struct('Space',space,'U',coefficients));
            p=mdemat.application.experiment.resultPresentation(result);view=p.Views(1);
            expected=mdemat.common.fem.interiorSamplingPlan(space,3,closedCells=true);
            % Scalar, equal per-axis and excessive requests share the same
            % maximal complete isotropic grid under a nine-point/cell cap.
            for requested={4,[4,4],1e9}
                result.Details.DisplayResolution=requested{1};
                data=mdemat.application.experiment.resultViewData(result,view,maxPoints=9*space.NMeshElements);
                test.verifyEqual(size(data.Samples.Coordinates,2),9*space.NMeshElements);
                test.verifyEqual(data.Samples.Coordinates,expected.Coordinates);
                test.verifyEqual(data.Samples.Connectivity,expected.Connectivity);
                test.verifyEqual(data.Samples.Values, ...
                    expected.Coordinates(1,:)+2*expected.Coordinates(2,:),'AbsTol',4e-12);
            end
            test.verifyEqual(result.Solution.U,coefficients);
        end
        function radiationDirectionsUseWeightedMacroMomentsAndNativeAngularSamples(test,AngularModes)
            space=spatialSpace();
            macro=mdemat.common.spm.angularSpace(1,2,reduction='symmetry',np=8);
            macro.Mass=[2,.3;.3,1];
            micro=mdemat.custom.kinetic.angularSamples(1,AngularModes,reduction='symmetry');
            velocity=mdemat.custom.kinetic.WeightedSumSpace(macro,micro, ...
                lhsWeight=[2;.5],rhsWeight=linspace(.3,.7,AngularModes).');
            state=mdemat.application.radiation.MacroMicroState(space,velocity);
            state.Dofs.U=[space.fit(@(x)1+x(1,:)),space.fit(@(x).2-x(1,:))];
            state.Dofs.G=[space.fit(.4),space.fit(@(x).5+x(1,:)), ...
                .01*(1:space.NGlobalDofs).'*(3:AngularModes)];
            original=state.Dofs;
            result=mdemat.common.execution.exampleResult("radiation","direction","structured",state=state);
            presentation=mdemat.application.experiment.resultPresentation(result);
            views=presentation.Views([presentation.Views.Field]=="Distribution");
            test.verifyNumElements(views,micro.NPoints);
            plan=mdemat.common.fem.interiorSamplingPlan(space, ...
                mdemat.utils.visual.samplingResolution(space.Element.Degree),closedCells=true);
            for view=views
                data=mdemat.application.experiment.resultViewData(result,view);
                expected=state.distribution(plan.Nodes,view.Velocity);
                test.verifyEqual(data.Samples.Values,expected.','AbsTol',4e-12);
            end
            test.verifyEqual(state.Dofs,original);
        end
        function plasmaSlicesAndApPotentialUseTheActualPhysicalScaling(test,HermiteModes)
            space=spatialSpace();velocity=mdemat.common.spm.hermiteSpace(1,HermiteModes,temperature=3);
            for ap=[false,true]
                if ap,state=mdemat.application.plasma.ApHermiteState(space,velocity);
                else,state=mdemat.application.plasma.HermiteState(space,velocity);end
                state.Coefs.T0=3;
                state.Dofs.D=[space.fit(@(x)1+x(1,:)),space.fit(.2),space.fit(-.1),space.fit(.05), ...
                    zeros(space.NGlobalDofs,HermiteModes-4)];
                if ap
                    state.Coefs.sqrtRhoInf=space.fit(@(x)1+.2*x(1,:));
                    state.Dofs.Psi=space.fit(@(x)2-x(1,:));state.Dofs.Q=space.fit(.1);
                else
                    state.Dofs.P=space.fit(@(x)2-x(1,:));state.Dofs.E=space.fit(.1);
                end
                dofs=state.Dofs;
                result=mdemat.common.execution.exampleResult("plasma","slice","structured",state=state);
                presentation=mdemat.application.experiment.resultPresentation(result);
                views=presentation.Views([presentation.Views.Field]=="Distribution");test.assertNotEmpty(views);
                plan=mdemat.common.fem.interiorSamplingPlan(space, ...
                    mdemat.utils.visual.samplingResolution(space.Element.Degree),closedCells=true);
                for view=views
                    data=mdemat.application.experiment.resultViewData(result,view);
                    test.verifyEqual(data.Samples.Values,state.distribution(plan.Nodes,view.Velocity).','AbsTol',4e-12);
                end
                potential=presentation.Views([presentation.Views.Field]=="Potential");
                values=mdemat.application.experiment.resultViewData(result,potential);x=values.Samples.Coordinates;
                expected=2-x(1,:);if ap,expected=3*expected./(1+.2*x(1,:));end
                test.verifyEqual(values.Samples.Values,expected,'AbsTol',4e-12);
                test.verifyEqual(state.Dofs,dofs);
            end
        end
        function defaultReportKeepsMeasurementsWithoutCheckpointOrSourceInventories(test)
            accuracy=table([.5;.25],[.1;.025],'VariableNames',{'H','L2'});
            numerical=struct('InitialMass',2,'FinalMass',2,'MassChange',0,'AssemblySeconds',.1, ...
                'Time',struct('Steps',3,'ElapsedSeconds',.2,'Checkpoint',struct('State',ones(1000,1),'Callback',@neverCall)), ...
                'Runtime',struct('ElapsedSeconds',.3,'Scope','Accepted ODE segment; excludes assembly'));
            result=mdemat.common.execution.exampleResult("hyperbolic","space","structured", ...
                solution=struct('U',[1;2],'Time',.25),tables=struct('Accuracy',accuracy),report=numerical);
            observation=struct('Status','COMPLETED','Time',.25,'AcceptedSteps',3,'ElapsedSeconds',.5, ...
                'Memory',struct('StartBytes',100,'EndBytes',120,'SampledMaxBytes',130,'PeakMeasured',false), ...
                'SourceIdentity',struct('StartStamp','abc','EndStamp','abc','Consistent',true, ...
                'ChangedFiles',strings(0,1),'BaselineLoadedDefinitions',repmat("internal",1000,1)));
            report=mdemat.application.experiment.scientificReport(result,observation=observation);
            test.verifyTrue(mdemat.utils.base.isPlainValue(report));
            test.verifyEqual(report.AcceptedTime,.25);test.verifyEqual(report.Diagnostics.MassChange,0);
            test.verifyEqual(report.Accuracy.Accuracy.Columns.L2,accuracy.L2);
            test.verifyEqual(report.Runtime.Experiment.Memory.SampledMaxBytes,130);
            test.verifyFalse(report.Runtime.Experiment.Memory.PeakMeasured);
            test.verifyEqual(report.Runtime.Numerical.AssemblySeconds,.1);
            test.verifyEqual(report.Runtime.Time.ElapsedSeconds,.2);
            test.verifyEqual(report.Runtime.Solver.ElapsedSeconds,.3);
            test.verifyEqual(report.Runtime.Solver.Scope,'Accepted ODE segment; excludes assembly');
            test.verifyTrue(report.Provenance.SourceIdentity.Consistent);
            text=jsonencode(report);test.verifyFalse(contains(text,'Checkpoint'));
            test.verifyFalse(contains(text,'BaselineLoadedDefinitions'));test.verifyFalse(contains(text,'Callback'));
        end
        function declaredAcceptedTimePrecedesIndependentDiagnosticHistory(test)
            space=spatialSpace();velocity=mdemat.common.spm.hermiteSpace(1,4,temperature=1);
            state=mdemat.application.plasma.HermiteState(space,velocity);
            state.Dofs.D=[space.fit(1),zeros(space.NGlobalDofs,3)];state.Dofs.P=space.fit(0);state.Dofs.E=space.fit(0);
            state.Coefs.T0=1;state.History.time=.1;state.bindTimeSource(@().25);
            result=mdemat.common.execution.exampleResult("plasma","accepted","structured",state=state);
            p=mdemat.application.experiment.resultPresentation(result);view=p.Views([p.Views.Field]=="Density");
            data=mdemat.application.experiment.resultViewData(result,view);
            test.verifyEqual(data.Time,.25);
            state.bindTimeSource([]);
            result.Details.AcceptedBoundary=struct('Time',.3);
            data=mdemat.application.experiment.resultViewData(result,view);test.verifyEqual(data.Time,.3);
            report=mdemat.application.experiment.scientificReport(result);test.verifyEqual(report.AcceptedTime,.3);
            test.verifyEqual(state.History.time,.1);
        end
        function oldPortableStateNamesUseOnlyTheFixedCurrentConstructors(test)
            state=mdemat.custom.execution.State();state.setDof('U',[1;2]);
            result=mdemat.common.execution.exampleResult("ode","inspection","notApplicable",state=state);
            record=mdemat.application.experiment.portableResult(result);
            test.verifyEqual(record.Result.State.Class,'mdemat.custom.execution.State');
            record.Result.State.Class='mdemat.custom.State';
            restored=mdemat.application.experiment.restorePortableResult(record);
            test.verifyClass(restored.State,'mdemat.custom.execution.State');test.verifyEqual(restored.State.Dofs,state.Dofs);
            record.Result.State.Class='java.lang.Runtime';
            test.verifyError(@()mdemat.application.experiment.restorePortableResult(record),'mdemat:experiment:PortableState');
        end
    end
end
function space=spatialSpace()
mesh=mdemat.data.mesh.Grid({[0,.3,1]});
space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1,conformity="L2"));
end
function neverCall()
error('mdemat:test:NeverCall','Default report must not visit executable state.');
end
