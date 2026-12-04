classdef TestProblemExperimentViews < matlab.unittest.TestCase
    % Stop real plotted problem entries, never a synthetic display-only path.
    properties(TestParameter)
        entry = {"vanDerPolExample","protheroRobinsonExample", ...
            "protheroRobinsonConvergenceStudy","heatEquationExample", ...
            "heatExample","affineDiffusionExample", ...
            "heatConservationStudy","porousMediumExample","burgersExample"}
    end
    methods(Test)
        function acceptedPlotsAndNumericalValuesSurviveARealStop(test,entry)
            before=findall(groot,'Type','figure');visible=get(groot,'DefaultFigureVisible');
            test.addTeardown(@()restoreGraphics(before,visible));
            set(groot,'DefaultFigureVisible','off');
            definition=mdemat.application.experiment.exampleDefinition(entry);
            parameters=definition.SampleParameters;parameters.plot=true;
            parameters.outputDirectory="";
            if isfield(parameters,'methods')
                methods=definition.Parameters([definition.Parameters.Name]=="methods").Choices;
                if any(string(methods)=="Be"),parameters.methods="Be";
                else,parameters.methods="Bdf2";end
            end
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest(entry,parameters));
            test.addTeardown(@()delete(owner));
            listener=addlistener(owner,'Changed',@stopAtAccepted);
            test.addTeardown(@()delete(listener));
            value=owner.run();
            test.verifyEqual(owner.State,"PARTIAL");test.verifyEmpty(owner.Result);
            test.verifyNotEmpty(value);test.verifyEqual(value,owner.PartialResult);
            test.verifyGreaterThan(owner.ObservationReport.AcceptedSteps,0);
            test.verifyGreaterThan(owner.ObservationReport.Time,0);
            test.verifyNotEmpty(fieldnames(value.Visualization));
            created=setdiff(findall(groot,'Type','figure'),before);
            test.verifyNotEmpty(created,'A real accepted frame must remain available after stop.');
            test.verifyEmpty(fieldnames(owner.Error)); % a stop is control flow, not a numerical failure
            test.verifyEmpty(owner.ObservationErrors);
        end
    end
end
function stopAtAccepted(source,~)
if source.State=="RUNNING"&&isfield(source.Progress,'Boundary')&& ...
        strcmp(source.Progress.Boundary.Kind,'accepted')&&source.Progress.AcceptedStep>0
    source.cancel();
end
end
function restoreGraphics(before,visible)
set(groot,'DefaultFigureVisible',visible);
figures=setdiff(findall(groot,'Type','figure'),before);
delete(figures(isgraphics(figures)));
end
