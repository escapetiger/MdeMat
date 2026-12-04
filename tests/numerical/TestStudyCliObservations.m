classdef TestStudyCliObservations < matlab.unittest.TestCase
    % Real CLI plots use scientific nodes without changing accepted numerics.
    methods (TestClassSetup)
        function examples(test)
            root=mdemat.utils.environment.toolboxRoot();
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples','plasma')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples','parabolic')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(root),'tests','helpers')));
        end
    end
    properties (TestParameter)
        Entry={"plasmaTimeStudy","plasmaOrderStudy","plasmaReferenceStudy"}
    end
    methods (Test)
        function plasmaPrimaryTrajectoryDrawsEveryRequestedNodeOnlyOncePerStudy(test,Entry)
            before=findall(groot,'Type','figure');timers=timerfindall;
            visible=get(groot,'DefaultFigureVisible');axesHook=get(groot,'DefaultAxesCreateFcn');
            seen=containers.Map('KeyType','char','ValueType','any');seen('Times')=[];seen('Listeners')={};seen('Layouts')={};
            guard=onCleanup(@()restoreGraphics(before,visible,axesHook,seen)); %#ok<NASGU>
            set(groot,'DefaultFigureVisible','off','DefaultAxesCreateFcn',@(axes,~)watchAxes(axes,seen));
            nodes=[0,.0005,.001,.0015,.002];
            baseline=namedargs2cell(exampleTestOptions(Entry,struct()));plain=feval(Entry,baseline{:});
            parameters=exampleTestOptions(Entry,struct('plot',true,'plotTimes',nodes,'plotInterval',[]));
            args=namedargs2cell(parameters);shown=feval(Entry,args{:});
            test.verifyEqual(shown.State.Dofs,plain.State.Dofs);
            names=fieldnames(plain.Tables);test.verifyEqual(fieldnames(shown.Tables),names);
            for name=reshape(string(names),1,[])
                test.verifyEqual(table2cell(shown.Tables.(name)),table2cell(plain.Tables.(name)));
            end
            owned=setdiff(findall(groot,'Type','figure'),before);
            layouts=findall(owned,'Type','tiledlayout');
            for index=1:numel(layouts)
                actualTitle=layouts(index).Title;
                fprintf('CLI_OBSERVATION_FINAL_TITLE %s layout=%s %s\n', ...
                    class(actualTitle),class(layouts(index)),char(join(string(actualTitle.String),' ')));
            end
            observed=seen('Times');
            test.verifyTrue(all(ismember(nodes,observed)),sprintf('Actual CLI times: %s',mat2str(observed)));
            test.verifyGreaterThanOrEqual(numel(owned),1);test.verifyLessThanOrEqual(numel(owned),2);
            test.verifyEqual(timerfindall,timers);
            clear guard
            test.verifyEqual(findall(groot,'Type','figure'),before);
            test.verifyEqual(get(groot,'DefaultFigureVisible'),visible);
            test.verifyEqual(get(groot,'DefaultAxesCreateFcn'),axesHook);
        end
        function dynamicAccuracyObservesOnlyTheLastPrimaryCase(test)
            before=findall(groot,'Type','figure');visible=get(groot,'DefaultFigureVisible');
            guard=onCleanup(@()restoreFigures(before,visible)); %#ok<NASGU>
            set(groot,'DefaultFigureVisible','off');
            plain=diffusionStudy(experiment="space",resolution=2,levels=2, ...
                finalTime=.002,dt=.001,plot=false);
            shown=diffusionStudy(experiment="space",resolution=2,levels=2, ...
                finalTime=.002,dt=.001,plot=true,plotInterval=.0005);
            test.verifyEqual(table2cell(shown.Tables.Accuracy),table2cell(plain.Tables.Accuracy));
            test.verifyEqual(shown.Report.ActualSolves,4);
            owned=setdiff(findall(groot,'Type','figure'),before);
            test.verifyNumElements(owned,2); % One physical comparison, one accuracy curve.
            test.verifyTrue(isgraphics(shown.Visualization,'figure'));
        end
    end
end
function watchAxes(axes,seen)
% The renderer writes tiledlayout.Title, not the ordinary axes Title text.
% Register on that exact object after nexttile has assigned the axes parent.
owner=axes.Parent;
while ~isempty(owner)&&~isa(owner,'matlab.graphics.layout.TiledChartLayout')
    if ~isprop(owner,'Parent'),return;end
    owner=owner.Parent;
end
if isempty(owner),return;end
layouts=seen('Layouts');
for k=1:numel(layouts),if isequal(layouts{k},owner),return;end,end
layouts{end+1}=owner;seen('Layouts')=layouts;
text=owner.Title;
fprintf('CLI_OBSERVATION_TITLE_CLASS %s layout=%s\n',class(text),class(owner));
% R2025b layout.Text.String is not SetObservable. Its native clean event
% fires after each real drawnow frame, including invisible test figures.
listener=addlistener(text,'MarkedClean',@(~,~)rememberTime(text,seen));
owned=seen('Listeners');owned{end+1}=listener;seen('Listeners')=owned;
end
function rememberTime(text,seen)
if ~isgraphics(text),return;end
label=join(string(text.String),' ');token=regexp(char(label),' at t = ([0-9.eE+-]+)','tokens','once');
if isempty(token),return;end
time=str2double(token{1});
if isfinite(time)
    seen('Times')=[seen('Times'),time];
    fprintf('CLI_OBSERVATION_TITLE_TIME %.17g %s\n',time,char(label));
end
end
function restoreGraphics(before,visible,axesHook,seen)
set(groot,'DefaultAxesCreateFcn',axesHook);
listeners=seen('Listeners');for k=1:numel(listeners),if isvalid(listeners{k}),delete(listeners{k});end,end
restoreFigures(before,visible);
end
function restoreFigures(before,visible)
delete(setdiff(findall(groot,'Type','figure'),before));set(groot,'DefaultFigureVisible',visible);
end
