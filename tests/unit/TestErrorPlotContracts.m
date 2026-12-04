classdef TestErrorPlotContracts < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % Error plots retain actual coordinates, references and metric identity.
    methods (TestClassSetup)
        function enableActualExamples(test)
            root=mdemat.utils.environment.toolboxRoot();
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples','ode')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples','parabolic')));
        end
    end
    methods (Test)
        function retainedProtheroTimeStepIsTheConvergenceCoordinate(test)
            tab=table([.1;.05;.025],[.01;.0025;.000625], ...
                'VariableNames',{'TimeStep','AbsoluteError'});
            source=example(struct('Method_001',tab));
            presentation=mdemat.application.experiment.resultPresentation(source);
            view=presentation.Views;test.assertNumElements(view,1);
            test.verifyEqual(view.X,"TimeStep");test.verifyEqual(view.Scale,"loglog");
            data=mdemat.application.experiment.resultViewData(source,view);
            test.verifyEqual(data.X,tab.TimeStep);test.verifyEqual(data.Y,tab.AbsoluteError);
            test.verifyEqual(source.Tables.Method_001,tab);
        end
        function finalErrorComparesActualMethodCategoriesInOriginalOrder(test)
            tab=table(["Sdirk2";"Be";"Exrk4"],[.02;.1;.0001], ...
                'VariableNames',{'Method','AbsoluteError'});
            source=example(struct('FinalError',tab));
            p=mdemat.application.experiment.resultPresentation(source);test.assertNumElements(p.Views,1);
            test.verifyEqual(p.Views.Category,"Method");test.verifyEqual(p.Views.X,"");
            test.verifyEqual(p.Views.Scale,"linear");
            data=mdemat.application.experiment.resultViewData(source,p.Views);
            test.verifyEqual(data.X,(1:height(tab)).');test.verifyEqual(data.Y,tab.AbsoluteError);
            test.verifyEqual(data.XTicks,data.X);test.verifyEqual(data.XTickLabels,tab.Method);
            test.verifyTrue(data.Stem);test.verifyEqual(data.XLabel,"Method");
            bounded=mdemat.application.experiment.resultViewData(source,p.Views,maxPoints=2);
            test.verifyEqual(bounded.X,[1;3]);test.verifyEqual(bounded.XTickLabels,tab.Method([1,3]));
        end
        function declaredPlasmaDifferencesRemainAccuracyAndUseRealMeshControls(test)
            tab=table([8;16;32],[4;8;16],[.1;.025;.00625], ...
                [.02;.005;.00125],[.01;.0025;.000625], ...
                'VariableNames',{'nx','nModes','D_all','Psi','Q'});
            tab.Properties.UserData=struct('ErrorColumns',{{'D_all','Psi','Q'}}, ...
                'PlotXAxis','nx','PlotScale','loglog', ...
                'Comparison','consecutive spatial/mode levels', ...
                'Reference','next finer accepted solution; not an exact solution');
            source=example(struct('Study1',tab));
            selected=mdemat.application.experiment.scientificTables(source.Tables);
            test.verifyEqual(selected.Study1,tab);
            report=mdemat.application.experiment.scientificReport(source);
            test.verifyTrue(isfield(report.Accuracy,'Study1'));
            test.verifyEqual(report.Accuracy.Study1.Columns.D_all,tab.D_all);
            p=mdemat.application.experiment.resultPresentation(source);test.verifyNumElements(p.Views,3);
            test.verifyEqual(sort([p.Views.Y]),["D_all","Psi","Q"]);
            for view=p.Views
                data=mdemat.application.experiment.resultViewData(source,view);
                test.verifyEqual(data.X,tab.nx);test.verifyEqual(data.Y,tab.(view.Y));
                test.verifyEqual(data.Scale,"loglog");
            end
        end
        function declaredModalNormsArePlottableButNeverRelabelledAsErrors(test)
            tab=table((0:3).',[.1;.03;.01;.003],[NaN;.02;.005;.001], ...
                'VariableNames',{'k','freeStreamingEstimate','nx16'});
            tab.Properties.UserData=struct('ValueColumns',{{'freeStreamingEstimate','nx16'}}, ...
                'PlotXAxis','k','PlotScale','semilogy','PlotRows',(2:4).', ...
                'Comparison','per-Hermite-mode spatial L2 norm', ...
                'Reference','free-streaming size estimate; not an exact solution');
            source=example(struct('Study6',tab));
            report=mdemat.application.experiment.scientificReport(source);
            test.verifyFalse(isfield(report.Accuracy,'Study6'));
            test.verifyTrue(isfield(report.Diagnostics,'Study6'));
            p=mdemat.application.experiment.resultPresentation(source);test.verifyNumElements(p.Views,2);
            for view=p.Views
                data=mdemat.application.experiment.resultViewData(source,view);
                value=tab.(view.Y);
                test.verifyEqual(data.X,[1;2;3]);test.verifyEqual(data.Y,value(2:4));
                test.verifyEqual(data.Scale,"semilogy");
            end
            test.verifyEqual(source.Tables.Study6,tab);
        end
        function ordinaryFieldNamesDoNotInventAnErrorMetric(test)
            tab=table([1;2],[3;4],'VariableNames',{'D_all','Q'});
            source=example(struct('Diagnostics',tab));
            p=mdemat.application.experiment.resultPresentation(source);
            test.verifyEmpty(p.Views);
            report=mdemat.application.experiment.scientificReport(source);
            test.verifyFalse(isfield(report.Accuracy,'Diagnostics'));
        end
        function exactZeroErrorsAreVisibleWithoutInventingPositiveValues(test)
            tab=table([.5;.25;.125],zeros(3,1),'VariableNames',{'H','L2'});
            source=example(struct('Accuracy',tab));
            p=mdemat.application.experiment.resultPresentation(source);test.assertNumElements(p.Views,1);
            data=mdemat.application.experiment.resultViewData(source,p.Views);
            test.verifyEqual(data.Y,tab.L2);test.verifyEqual(data.RequestedScale,"loglog");
            test.verifyEqual(data.Scale,"semilogx");test.verifySubstring(data.ScaleNote,'All finite errors are zero');
            test.verifyEqual(source.Tables.Accuracy,tab);
        end
        function aFailedStudyDoesNotOfferAnEmptyErrorGraph(test)
            tab=table([.5;.25],[NaN;NaN],'VariableNames',{'H','L2'});
            source=example(struct('Accuracy',tab));
            p=mdemat.application.experiment.resultPresentation(source);
            test.verifyEmpty(p.Views);test.verifyNumElements(p.Tables,1);
            test.verifySubstring(join(p.Limitations,newline),'has no finite evaluations');
            test.verifyEqual(source.Tables.Accuracy,tab);
        end
        function savedReferencesGiveTheSameLiveAndFinalPointwiseError(test)
            times=[0,.03,.08];reference=exp(-times);numeric=reference+[0,.001,-.002];
            live=mdemat.common.execution.exampleResult("ode","trajectory","notApplicable", ...
                solution=struct('Method',"Be",'U',numeric(end),'Time',times(end), ...
                    'Times',times,'Trajectory',numeric,'ReferenceValues',reference));
            final=mdemat.common.execution.exampleResult("ode","trajectory","notApplicable", ...
                details=struct('names',{{'Be'}},'times',{{times}},'solutions',{{numeric}}, ...
                    'referenceValues',{{reference}}));
            first=mdemat.application.experiment.resultPresentation(live);
            last=mdemat.application.experiment.resultPresentation(final);
            a=first.Views([first.Views.Kind]=="trajectoryError");
            b=last.Views([last.Views.Kind]=="trajectoryError");
            test.assertNumElements(a,1);test.assertNumElements(b,1);
            test.verifyEqual(a.Id,b.Id);test.verifyEqual(a.SeriesKey,"be");
            da=mdemat.application.experiment.resultViewData(live,a);
            db=mdemat.application.experiment.resultViewData(final,b);
            test.verifyEqual(da.X,times);test.verifyEqual(da.Y,abs(numeric-reference));
            test.verifyEqual(db.X,da.X);test.verifyEqual(db.Y,da.Y);
            test.verifyEqual(da.Time,times(end));test.verifyEqual(da.Scale,"semilogy");
            test.verifyEqual(da.Y(1),0,'Zero error is retained, never replaced by epsilon for a log plot.');
            test.verifyEqual(live.Solution.Trajectory,numeric);
        end
        function continuousAndSemidiscreteHeatErrorsStayDistinct(test)
            x=[.2,.5,.8];values=[.2,.9,.3;.1,.8,.4];
            continuous=[.1;.7;.3];semidiscrete=[.15;.75;.35];
            source=mdemat.common.execution.exampleResult("ode","heat","structured", ...
                solution=values,details=struct('x',x,'names',{{'Be','Exrk4'}}, ...
                'continuousExact',continuous,'semiDiscreteExact',semidiscrete,'finalTime',.2));
            p=mdemat.application.experiment.resultPresentation(source);
            errors=p.Views([p.Views.Kind]=="profileError");test.verifyNumElements(errors,4);
            for view=errors
                data=mdemat.application.experiment.resultViewData(source,view);
                ref=source.Details.(view.Field);
                test.verifyEqual(data.Samples.Coordinates,x);
                test.verifyEqual(data.Samples.Values,abs(values(view.Index,:)-ref.'));
                test.verifyEqual(data.Scale,"semilogy");test.verifyEqual(data.Time,.2);
            end
        end
        function anUnavailableReferenceNeverCreatesAFictitiousError(test)
            source=mdemat.common.execution.exampleResult("ode","trajectory","notApplicable", ...
                details=struct('names',{{'Exrk4'}},'times',{{[0,.1]}},'solutions',{{[1,.9]}}));
            p=mdemat.application.experiment.resultPresentation(source);
            test.verifyFalse(any([p.Views.Kind]=="trajectoryError"));
        end
        function actualProtheroAndHeatExamplesRetainTheReferencesUsedByCliPlots(test)
            args=namedargs2cell(exampleTestOptions("protheroRobinsonExample",struct('methods',"Exrk4")));
            result=protheroRobinsonExample(args{:});
            test.verifyNumElements(result.Details.referenceValues,1);
            test.verifyEqual(result.Details.referenceValues{1},exp(-result.Details.times{1}));
            presentation=mdemat.application.experiment.resultPresentation(result);
            view=presentation.Views([presentation.Views.Kind]=="trajectoryError");test.assertNumElements(view,1);
            data=mdemat.application.experiment.resultViewData(result,view);
            test.verifyEqual(data.Y,abs(result.Details.solutions{1}-result.Details.referenceValues{1}));
            test.verifyEqual(result.Tables.FinalError.AbsoluteError,data.Y(end));
            test.verifyEqual(result.Details.finalErrors,data.Y(end));
            test.verifyEqual(result.Tables.FinalError.Properties.UserData.AcceptedTimes,data.Time);
            test.verifyEqual(result.Tables.FinalError.Properties.UserData.TargetTime,result.Details.finalTime);
            args=namedargs2cell(exampleTestOptions("heatEquationExample",struct('methods',"Exrk4")));
            heat=heatEquationExample(args{:});
            presentation=mdemat.application.experiment.resultPresentation(heat);
            views=presentation.Views([presentation.Views.Kind]=="profileError");test.verifyNumElements(views,2);
            test.verifyEqual(sort([views.Field]),["continuousExact","semiDiscreteExact"]);
            for view=views
                data=mdemat.application.experiment.resultViewData(heat,view);
                reference=heat.Details.(view.Field);
                test.verifyEqual(data.Samples.Values,abs(heat.Solution(1,:)-reference.'));
            end
        end
    end
end

function value=example(tables)
value=mdemat.common.execution.exampleResult("test","accuracy","notApplicable",tables=tables);
end
