function report=verifyGuiStudyControls(options)
%VERIFYGUISTUDYCONTROLS Real classification, output timing and readable inputs.
% Run serially in a fresh native MATLAB process. Each viewport owns fresh
% windows. Local heat runs use the actual GUI controller and an independent
% discrete Fourier oracle; neither numerical results nor widgets are injected.
arguments
    options.outputDirectory (1,1) string = "outputs/checks/gui-study-controls"
end
if ~isfolder(options.outputDirectory),mkdir(options.outputDirectory);end
original=environment();guard=onCleanup(@()restoreEnvironment(original));
sizes={[1320,900],[1120,760]};labels=["desktop","laptop"];
records=cell(1,numel(sizes));
for index=1:numel(sizes)
    browser=classification(sizes{index},labels(index),options.outputDirectory);
    [interval,advanced,numerical,schedule]=heatExperiment(sizes{index},labels(index),options.outputDirectory);
    records{index}=struct('Viewport',sizes{index},'Classification',browser, ...
        'Interval',interval,'Advanced',advanced,'ScheduleChanges',schedule,'Numerical',numerical);
end
drawnow;resources=checkEnvironment(original);
assert(all(structfun(@(value)value,resources)),'mdemat:build:GuiStudyResources', ...
    'Study-control verification retained owned resources or changed caller state: %s.',jsonencode(resources));
report=struct('Version','1.0.0','Passed',true,'Viewports',[records{:}], ...
    'ClassificationUsesActualEntries',true,'SchedulesAreAtomicOptionsEdits',true, ...
    'ObservationDoesNotChangeAcceptedSteps',true,'UniformInputColumns',true, ...
    'IndependentFourierOracle',true,'Resources',resources,'OwnedResourcesReclaimed',true);
clear guard
end

function record=classification(viewport,label,directory)
before=findall(groot,'Type','figure');app=mdemat.experiments(visible="off");
guard=onCleanup(@()release(app,before));setViewport(app,viewport);
app.selectExample("poissonExample");app.setParameters(struct('resolution',[5,4]));
app.selectExample("transportStudy");definition=mdemat.application.experiment.exampleDefinition("transportStudy");
initial=mdemat.application.experiment.validateRequest(app.SelectedId,app.parameters());
assert(app.SelectedProblemId=="transportStudy"&& ...
    isequaln(initial.EffectiveParameters.resolution,definition.SourceDefaults.resolution)&& ...
    initial.EffectiveParameters.dimension==definition.SourceDefaults.dimension&& ...
    ~isfield(app.parameters(),'resolution'),'mdemat:build:GuiStudyDefaults', ...
    'Selecting a real recipe must load its own defaults, not another equation''s draft.');
changeDropdown(app.Controls.ProblemDimension,2);changeDropdown(app.Controls.StudyKind,"space");
request=mdemat.application.experiment.validateRequest(app.SelectedId,app.parameters());
assert(app.SelectedId=="transportStudy"&&app.SelectedProblemId=="transportStudy"&& ...
    app.SelectedDimension==2&&app.SelectedStudyKind=="space"&& ...
    request.EffectiveParameters.dimension==2&&request.EffectiveParameters.experiment=="space"&& ...
    ismember("transportStudy",string(app.Controls.Examples.ItemsData))&&isempty(app.Controller), ...
    'mdemat:build:GuiStudyClassification','Native dimension/study selectors must configure the actual transport entry.');
assert(isempty(app.InterfaceErrors)&&~app.workerStatus().Running, ...
    'mdemat:build:GuiStudyClassification','Browsing classification must not run a mathematical job or prepare a worker.');
app.Figure.Visible='on';
controls={app.Controls.ProblemDimension,app.Controls.StudyKind,app.Controls.ExperimentWorkflow};
names=["ProblemDimension","StudyKind","ExperimentWorkflow"];
capture=captureControls(app,viewport,fullfile(directory,"browser-"+label+".png"), ...
    controls,names,repmat([100,28],3,1),[]);
record=struct('SelectedId',app.SelectedId,'EquationId',app.SelectedProblemId, ...
    'Dimension',app.SelectedDimension,'StudyKind',app.SelectedStudyKind, ...
    'SourceDefaultsIndependent',true,'NoNumericalJob',true,'Capture',capture);
app.close();clear guard
end

function [interval,advanced,numerical,schedule]=heatExperiment(viewport,label,directory)
before=findall(groot,'Type','figure');app=mdemat.experiments(visible="off");
guard=onCleanup(@()release(app,before));setViewport(app,viewport);
requested=0:.005:.04;
parameters=struct('method',"fdm",'meshType',"structured",'resolution',16, ...
    'integrator',"be",'finalTime',.04,'dt',.01,'plot',true);
app.selectExample("heatExample");app.setParameters(parameters);app.enterExperiment();app.selectSettings("display");
schedule=exerciseSchedules(app,requested);
originalVisibility=get(groot,'DefaultFigureVisible');
visibility=onCleanup(@()set(groot,'DefaultFigureVisible',originalVisibility));
set(groot,'DefaultFigureVisible','off');clock=tic;
run=app.runSelected(queued=false,isolated=false);clear visibility
assert(toc(clock)<180&&run.State=="COMPLETED",'mdemat:build:GuiStudyRun', ...
    'The real fixed-interval heat experiment failed: %s.',jsonencode(run.Error));
intervalValues=run.Result.Solution.Values;intervalTime=run.Result.Solution.Time;
intervalSteps=run.ObservationReport.AcceptedSteps;frames=run.CapturedFrames;
oracle=checkFrames(frames,requested);
assert(intervalTime==.04&&intervalSteps==4&&numel(frames)==9, ...
    'mdemat:build:GuiStudyAcceptedSteps','Observation times must retain nine nodes without extending T or changing four BE steps.');
status=app.workerStatus();
assert(~run.WorkerInfo.Isolated&&~status.Running&&app.InterfaceStatistics.WorkerPrewarms==0, ...
    'mdemat:build:GuiStudyLocalRun','The hidden synchronous local verification must not start another numerical process.');
app.Figure.Visible='on';replay=tic;
while app.InterfaceStatistics.RequestedFramesPresented<9&&toc(replay)<15,pause(.025);end
assert(app.InterfaceStatistics.RequestedFramesPresented==9, ...
    'mdemat:build:GuiStudyPresentation','All nine requested observations must reach the genuine GUI presentation queue.');
assertArtist(app,frames{end});
app.selectSettings("display");app.Controls.Editor.scrollTo("plotInterval");
row=app.Controls.Editor.controls("plotInterval");
controls={app.Controls.TimeInterval,app.Controls.ObservationMode,app.Controls.ObservationCount, ...
    row.Label,row.Input,row.Reset};
names=["TimeInterval","ObservationMode","ObservationCount", ...
    "plotInterval.Label","plotInterval.Input","plotInterval.Reset"];
minimum=[160,24;160,28;80,24;80,24;160,28;42,28];
interval=captureControls(app,viewport,fullfile(directory,"interval-"+label+".png"), ...
    controls,names,minimum,[2,5]);
assert(string(app.Controls.TimeInterval.Text)=="t in [0, 0.04]"&& ...
    string(app.Controls.ObservationCount.Text)=="9 times / run", ...
    'mdemat:build:GuiStudyIntervalLabel','The display must show the effective simulation interval and exact observation count.');
parameters.plot=false;parameters.plotTimes=requested;parameters.plotInterval=[];
app.setParameters(parameters);clock=tic;
comparison=app.runSelected(queued=false,isolated=false);
assert(toc(clock)<180&&comparison.State=="COMPLETED"&& ...
    isequaln(comparison.Result.Solution.Values,intervalValues)&& ...
    isequaln(comparison.Result.Solution.Time,intervalTime)&& ...
    comparison.ObservationReport.AcceptedSteps==intervalSteps, ...
    'mdemat:build:GuiStudyScheduleEquivalence','Fixed spacing and the same explicit nodes must produce exactly the same accepted solution and step count.');
comparisonOracle=checkFrames(comparison.CapturedFrames,requested);
app.selectSettings("advanced");scroll(app.Controls.SettingsBody,app.Controls.ResourcePanel);
names=["WorkerThreads","WarmWorker","WorkerState","PlotBudget","VisualBudget","DisplayRate","ScaleMode"];
controls=cell(1,numel(names));
for index=1:numel(names),controls{index}=app.Controls.(names(index));end
minimum=[160,28;42,28;160,24;160,28;160,28;160,28;160,28];
advanced=captureControls(app,viewport,fullfile(directory,"advanced-"+label+".png"), ...
    controls,names,minimum,[1,4,5,6,7]);
displayX=interval.LeafChecks(2).Bounds(1);advancedX=advanced.LeafChecks(1).Bounds(1);
assert(abs(displayX-advancedX)<=2,'mdemat:build:GuiStudyAlignment', ...
    'Display and Advanced inputs must share the same label/value columns.');
assert(isempty(app.InterfaceErrors),'mdemat:build:GuiStudyInterfaceErrors', ...
    'The real study interaction reported an interface failure: %s.',jsonencode(app.InterfaceErrors));
numerical=struct('RequestedTimes',requested,'Interval',.005,'FinalTime',intervalTime, ...
    'AcceptedSteps',intervalSteps,'CapturedFrames',numel(frames),'RequestedFramesPresented',9, ...
    'DiscreteFourierMaximumError',oracle,'ExplicitTimesFourierMaximumError',comparisonOracle, ...
    'FinalValuesExactlyEqual',true,'FinalTimesExactlyEqual',true,'AcceptedStepsExactlyEqual',true, ...
    'NumericAndReferenceArtistsVerified',true,'NoExtraWorker',true, ...
    'DisplayInputX',displayX,'AdvancedInputX',advancedX);
app.close();clear guard
end

function records=exerciseSchedules(app,requested)
% Observe the actual callback without replacing its application behavior.
original=app.Controls.Editor.ChangedFcn;figure=app.Figure;
setappdata(figure,'GuiStudyOriginalChanged',original);setappdata(figure,'GuiStudyChanges',{});
app.Controls.Editor.ChangedFcn=@(sender,event)forwardEditorChange(sender,event,figure);
guard=onCleanup(@()restoreEditorCallback(app,original));
selections=["continuous","interval","times","continuous","interval"];
records=cell(1,numel(selections));
for index=1:numel(selections)
    before=getappdata(figure,'GuiStudyChanges');changeDropdown(app.Controls.ObservationMode,selections(index));
    after=getappdata(figure,'GuiStudyChanges');values=app.parameters();
    assert(numel(after)==numel(before)+1&&after{end}.Action=="editValues"&& ...
        all(isfield(after{end}.Value,{'plotTimes','plotInterval'})), ...
        'mdemat:build:GuiStudyAtomicSchedule','A schedule callback must commit both mutually exclusive options in one change.');
    request=mdemat.application.experiment.validateRequest(app.SelectedId,values);
    plan=mdemat.application.experiment.observationPlan(request.EffectiveParameters);
    assert(plan.Selection==selections(index)&&request.EffectiveParameters.finalTime==.04, ...
        'mdemat:build:GuiStudyAtomicSchedule','Choosing a display schedule must not change the physical final time.');
    records{index}=struct('Selection',selections(index),'ChangedEvents',1, ...
        'PlotTimes',values.plotTimes,'PlotInterval',values.plotInterval,'FinalTime',values.finalTime);
    if selections(index)=="times",app.Controls.Editor.setValue("plotTimes",requested);end
end
app.Controls.Editor.setValue("plotInterval",.005);
values=app.parameters();assert(isempty(values.plotTimes)&&values.plotInterval==.005);
clear guard
records=[records{:}];
end

function forwardEditorChange(sender,event,figure)
records=getappdata(figure,'GuiStudyChanges');records{end+1}=event;
setappdata(figure,'GuiStudyChanges',records);callback=getappdata(figure,'GuiStudyOriginalChanged');callback(sender,event);
end
function restoreEditorCallback(app,callback)
if isvalid(app),app.Controls.Editor.ChangedFcn=callback;end
end
function changeDropdown(control,value)
if isstring(value),value=char(value);end
control.Value=value;callback=control.ValueChangedFcn;callback(control,[]);
end

function maximum=checkFrames(frames,requested)
assert(numel(frames)==numel(requested),'mdemat:build:GuiStudyFrames','Every requested node must have one retained frame.');
maximum=0;h=2*pi/16;eigenvalue=4*sin(h/2)^2/h^2;
for index=1:numel(frames)
    frame=frames{index};time=frame.Data.Time;
    assert(abs(time-requested(index))<=4*eps(max(time,requested(index)))&& ...
        frame.Capture.ObservationTime==time&&frame.Capture.AcceptedTime<=.04+4*eps(.04), ...
        'mdemat:build:GuiStudyFrames','A retained observation must identify its real requested time and accepted support.');
    sample=frame.Data.Samples;
    if isfield(sample,'Axes'),x=sample.Axes{1};else,x=sample.Coordinates(1,:);end
    position=time/.01;left=floor(position+32*eps(max(1,position)));fraction=position-left;
    if abs(fraction)<64*eps,fraction=0;end
    first=(1+.01*eigenvalue)^(-left);second=(1+.01*eigenvalue)^(-left-1);
    expected=((1-fraction)*first+fraction*second)*sin(x);
    error=max(abs(sample.Values-expected),[],'all');maximum=max(maximum,error);
    assert(error<5e-12,'mdemat:build:GuiStudyFourier','Observed samples failed the independent centered-FDM/BE Fourier formula.');
    reference=frame.Data.References;
    assert(isscalar(reference)&&reference.Time==time&& ...
        max(abs(reference.Samples.Values-exp(-time)*sin(x)),[],'all')<5e-12, ...
        'mdemat:build:GuiStudyReference','The analytic reference must be present at the actual observation time.');
    if fraction>0
        assert(frame.Capture.Interpolation&& ...
            max(abs(frame.Capture.SourceTimes-.01*[left,left+1]))<3e-14&& ...
            abs(frame.Capture.Fraction-fraction)<3e-14, ...
            'mdemat:build:GuiStudySupport','Interpolated observations must identify their actual accepted endpoints and weight.');
    else
        assert(~frame.Capture.Interpolation,'mdemat:build:GuiStudySupport', ...
            'Accepted endpoints must not be labeled interpolated.');
    end
end
end

function assertArtist(app,frame)
numeric=findall(groot,'Tag','MdeMatNumeric');reference=findall(groot,'Tag','MdeMatReference');
numericMatches=arrayfun(@(artist)matchingLine(artist,frame.Data.Samples.Values),numeric);
referenceMatches=arrayfun(@(artist)matchingLine(artist,frame.Data.References.Samples.Values),reference);
assert(any(numericMatches)&&any(referenceMatches)&&app.InterfaceStatistics.LivePlotErrors==0, ...
    'mdemat:build:GuiStudyArtists','Actual numerical and analytic-reference artists must show the final retained node.');
end
function yes=matchingLine(artist,values)
yes=isprop(artist,'YData')&&isequaln(artist.YData(:),values(:));
end

function capture=captureControls(app,viewport,file,controls,names,minimum,aligned)
attempts=cell(1,4);
for attempt=1:4
    clock=tic;stable=0;last=[];checks=[];
    while toc(clock)<8
        drawnow;checks=leafChecks(controls,names,minimum,app.Figure,viewport);
        bounds=vertcat(checks.Bounds);passed=all([checks.Passed]);
        if ~isempty(aligned),passed=passed&&max(bounds(aligned,1))-min(bounds(aligned,1))<=2;end
        if passed&&isequal(bounds,last),stable=stable+1;elseif passed,stable=1;else,stable=0;end
        if stable>=3,break;end
        last=bounds;pause(.02);
    end
    [folder,name,extension]=fileparts(file);
    for paint=1:3
        settle=fullfile(folder,sprintf('%s-settle%d-%d%s',name,attempt,paint,extension));
        exportapp(app.Figure,settle);drawnow;pause(.05);
    end
    exportapp(app.Figure,file);image=imfinfo(file);
    checks=leafChecks(controls,names,minimum,app.Figure,viewport);bounds=vertcat(checks.Bounds);
    sameColumn=isempty(aligned)||max(bounds(aligned,1))-min(bounds(aligned,1))<=2;
    passed=stable>=3&&all([checks.Passed])&&sameColumn&& ...
        isequal(round(app.Figure.Position(3:4)),viewport)&&isequal([image.Width,image.Height],viewport);
    attempts{attempt}=struct('Passed',passed,'StableSamples',stable,'ImageSize',[image.Width,image.Height], ...
        'LeafChecks',checks,'UniformInputColumn',sameColumn);
    if passed
        capture=struct('File',string(file),'SHA256',fileDigest(file),'Viewport',viewport, ...
            'ImageSize',[image.Width,image.Height],'Attempts',attempt,'LeafChecks',checks, ...
            'InputColumnNames',names(aligned),'UniformInputColumn',sameColumn,'Passed',true);
        return;
    end
end
diagnostic=fullfile(folder,name+"-diagnostics.json");
writeBuildEvidence(diagnostic,struct('Passed',false,'Attempts',{attempts}));
error('mdemat:build:GuiStudyGeometry','A real viewport contains clipped or undersized controls. Inspect %s.',diagnostic);
end

function checks=leafChecks(controls,names,minimum,figure,viewport)
records=cell(1,numel(controls));
for index=1:numel(controls)
    component=controls{index};rect=getpixelposition(component,true);fully=containsRect([0,0,viewport],rect);
    visible=string(component.Visible)=="on";enabled=true;native=true;ancestors=cell(1,0);
    if isprop(component,'Enable'),enabled=string(component.Enable)=="on";end
    parent=component.Parent;
    while ~isempty(parent)&&parent~=figure
        clip=getpixelposition(parent,true);
        if isprop(parent,'InnerPosition')&&isprop(parent,'Position')&& ...
                (~isprop(parent,'Units')||string(parent.Units)=="pixels")
            inner=parent.InnerPosition;outer=parent.Position;
            if isnumeric(inner)&&numel(inner)==4&&isnumeric(outer)&&numel(outer)==4
                clip=[clip(1:2)+inner(1:2)-outer(1:2),inner(3:4)];
            end
        end
        shown=true;if isprop(parent,'Visible'),shown=string(parent.Visible)=="on";end
        selected=true;if isa(parent,'matlab.ui.container.Tab'),selected=parent.Parent.SelectedTab==parent;end
        scrolling=isprop(parent,'Scrollable')&&string(parent.Scrollable)=="on";
        inView=true;if scrolling,inView=isInScrollView(parent,component);end
        ancestors{end+1}=struct('Class',string(class(parent)),'Clip',clip,'Visible',shown, ...
            'SelectedTab',selected,'Scrollable',scrolling,'InScrollView',inView); %#ok<AGROW>
        fully=fully&&containsRect(clip,rect);visible=visible&&shown&&selected;native=native&&inView;
        parent=parent.Parent;
    end
    sizeMet=all(isfinite(rect))&&all(rect(3:4)>=minimum(index,:));
    records{index}=struct('Name',names(index),'Class',string(class(component)),'Bounds',rect, ...
        'MinimumSize',minimum(index,:),'MinimumSizeMet',sizeMet,'Visible',visible, ...
        'Enabled',enabled,'Ancestors',{ancestors},'FullyInsideClips',fully, ...
        'NativeScrollVisible',native,'Passed',sizeMet&&visible&&enabled&&fully&&native);
end
checks=[records{:}];
end
function yes=containsRect(outer,inner)
yes=all(isfinite([outer,inner]))&&inner(1)>=outer(1)-1&&inner(2)>=outer(2)-1&& ...
    inner(1)+inner(3)<=outer(1)+outer(3)+1&&inner(2)+inner(4)<=outer(2)+outer(4)+1;
end
function setViewport(app,size)
app.Figure.WindowState='normal';app.Figure.Units='pixels';
position=app.Figure.Position;app.Figure.Position=[position(1:2),size];
end
function release(app,before)
if isvalid(app),app.close();end
created=setdiff(findall(groot,'Type','figure'),before);delete(created(isgraphics(created)));
end
function value=environment()
value=struct('Figures',findall(groot,'Type','figure'),'Timers',timerfindall, ...
    'Path',path,'RNG',rng,'Threads',maxNumCompThreads(), ...
    'FigureVisibility',get(groot,'DefaultFigureVisible'));
end
function checks=checkEnvironment(original)
checks=struct('Figures',isempty(setxor(findall(groot,'Type','figure'),original.Figures)), ...
    'Timers',isempty(setxor(timerfindall,original.Timers)),'Path',strcmp(path,original.Path), ...
    'RNG',isequal(rng,original.RNG),'Threads',maxNumCompThreads()==original.Threads, ...
    'FigureVisibility',isequal(get(groot,'DefaultFigureVisible'),original.FigureVisibility));
end
function restoreEnvironment(original)
path(original.Path);rng(original.RNG);maxNumCompThreads(original.Threads);
set(groot,'DefaultFigureVisible',original.FigureVisibility);
end
function hash=fileDigest(file)
stream=fopen(file,'rb');assert(stream>=0,'mdemat:build:GuiStudyEvidence','Cannot read the actual capture.');
guard=onCleanup(@()fclose(stream));bytes=fread(stream,Inf,'*uint8');
algorithm=java.security.MessageDigest.getInstance('SHA-256');algorithm.update(typecast(bytes(:),'int8'));
hash=string(lower(reshape(dec2hex(typecast(algorithm.digest(),'uint8'),2).',1,[])));
end
