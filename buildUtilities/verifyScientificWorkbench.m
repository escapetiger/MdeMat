function report=verifyScientificWorkbench(options)
%VERIFYSCIENTIFICWORKBENCH Actual English workflow and retained-node acceptance.
% Run serially in a fresh native MATLAB process. The numerical oracle is the
% discrete Fourier eigenmode of periodic centered differences with BE; it is
% independent of the plotting and snapshot implementations.
arguments
    options.outputDirectory (1,1) string = "outputs/checks/gui-design-visible"
end
if ~isfolder(options.outputDirectory),mkdir(options.outputDirectory);end
beforeFigures=findall(groot,'Type','figure');beforeTimers=timerfindall;
originalPath=path;originalRng=rng;originalThreads=maxNumCompThreads();
app=mdemat.experiments(visible="off");guard=onCleanup(@()release(app));
app.chooseFamily("parabolic");app.selectExample("heatExample");app.enterExperiment();
requested=[0,.005,.01,.015,.02,.025,.03,.04,.05];
app.setParameters(struct('method',"fdm",'meshType',"structured",'resolution',16, ...
    'integrator',"be",'finalTime',.04,'dt',.01,'plot',true,'plotTimes',requested));
app.selectSettings("display");
% Set the real browser viewport before its first native export. R2025b
% exportapp may cache the first canvas size despite a later genuine resize.
app.Figure.WindowState='normal';app.Figure.Units='pixels';
position=app.Figure.Position;app.Figure.Position=[position(1:2),1320,900];
app.Figure.Visible='on';drawnow;
configuration=fullfile(options.outputDirectory,'time-node-configuration.json');
app.saveConfiguration(configuration);app.loadConfiguration(configuration);
app.selectSettings("display");drawnow;
desktopSettings=captureViewport(app,[1320,900],fullfile(options.outputDirectory,'display-desktop.png'));
run=app.runSelected();clock=tic;
while ismember(run.State,["QUEUED","RUNNING"])&&toc(clock)<180,pause(.04);end
assert(run.State=="COMPLETED",'mdemat:build:ScientificWorkbenchRun', ...
    'Actual time-node worker did not complete: %s.',jsonencode(run.Error));
frames=run.CapturedFrames;assert(numel(frames)==8, ...
    'mdemat:build:ScientificWorkbenchNodes','Eight requested observations, including the initialized endpoint, must be retained.');
actual=zeros(1,numel(frames));observed=actual;maxError=0;allRequested=[];
app.showResults();replayClock=tic;
while app.InterfaceStatistics.RequestedFramesPresented<numel(frames)&&toc(replayClock)<15,pause(.025);end
assert(app.InterfaceStatistics.RequestedFramesPresented==numel(frames), ...
    'mdemat:build:ScientificWorkbenchReplay','Every retained observation must reach the lossless GUI replay queue.');
desktopResults=captureViewport(app,[1320,900],fullfile(options.outputDirectory,'results-desktop.png'),"results");
for k=1:numel(frames)
    frame=frames{k};actual(k)=frame.Capture.AcceptedTime;observed(k)=frame.Data.Time;
    assert(isequal(frame.Data.Time,frame.Capture.ObservationTime)&& ...
        all(frame.Capture.RequestedTimes<=actual(k)+32*eps), ...
        'mdemat:build:ScientificWorkbenchTime','Requested and genuine accepted times were confused.');
    samples=frame.Data.Samples;
    if isfield(samples,'Axes'),x=samples.Axes{1};else,x=samples.Coordinates(1,:);end
    h=2*pi/16;
    eigenvalue=4*sin(h/2)^2/h^2;
    position=observed(k)/.01;left=floor(position+32*eps(max(1,position)));fraction=position-left;
    if abs(fraction)<64*eps,fraction=0;end
    a=(1+.01*eigenvalue)^(-left);b=(1+.01*eigenvalue)^(-left-1);
    expected=((1-fraction)*a+fraction*b)*sin(x);
    if fraction>0
        assert(frame.Capture.Interpolation&& ...
            max(abs(frame.Capture.SourceTimes-.01*[left,left+1]))<3e-14&& ...
            abs(frame.Capture.Fraction-fraction)<3e-14, ...
            'mdemat:build:ScientificWorkbenchSupport','A requested interpolation must identify its genuine endpoints and weight.');
    else
        assert(~frame.Capture.Interpolation,'mdemat:build:ScientificWorkbenchSupport', ...
            'An initialized/accepted endpoint must not be mislabeled as interpolated.');
    end
    assert(isscalar(frame.Data.References)&&frame.Data.References.Time==observed(k), ...
        'mdemat:build:ScientificWorkbenchReference','The observation needs its actual-time analytic reference.');
    reference=frame.Data.References.Samples;
    assert(max(abs(reference.Values-exp(-observed(k))*sin(x)),[],'all')<5e-12, ...
        'mdemat:build:ScientificWorkbenchReference','The analytic reference must be resampled at the observation time.');
    difference=max(abs(samples.Values-expected),[],'all');maxError=max(maxError,difference);
    assert(difference<5e-12,'mdemat:build:ScientificWorkbenchOracle', ...
        'Retained node values failed the independent discrete Fourier oracle.');
    allRequested=[allRequested,frame.Capture.RequestedTimes]; %#ok<AGROW>
end
assert(max(abs(actual-[0,.01,.01,.02,.02,.03,.03,.04]))<3e-14&& ...
    max(abs(observed-requested(1:end-1)))<3e-14&& ...
    isequal(allRequested,requested(1:end-1))&& ...
    isequal(run.FrameCaptureReport.UnreachedTimes,.05)&& ...
    ~run.FrameCaptureReport.AllObservedNodesRetained, ...
    'mdemat:build:ScientificWorkbenchUnreached','Unreached nodes must remain explicit, without fabricated future values.');
[laptopSettings,laptopResults,laptopEvidence,supplemental]=captureLaptop(configuration,run.Result,frames,options.outputDirectory);
viewports=[desktopSettings,laptopSettings];resultViewports=[desktopResults,laptopResults];
leafChecks=[desktopSettings.LeafChecks,laptopSettings.LeafChecks, ...
    supplemental.LeafChecks,desktopResults.LeafChecks,laptopResults.LeafChecks];
retained=run.Result.Solution.Values;sequence=run.FrameSequence;
app.showCapturedFrame(1);drawnow;
ownedFigure=findall(groot,'Type','figure');ownedFigure=setdiff(ownedFigure,[beforeFigures;app.Figure]);
assert(isscalar(ownedFigure),'mdemat:build:ScientificWorkbenchFrameFigure','Review must retain one independent physical Figure.');
numericLine=findall(ownedFigure,'Tag','MdeMatNumeric');
assert(isscalar(numericLine)&&isequaln(numericLine.YData(:),frames{1}.Data.Samples.Values(:)), ...
    'mdemat:build:ScientificWorkbenchReplay','Review did not display the actual retained node.');
exported=fullfile(options.outputDirectory,'requested-node.png');app.exportPlot(exported);
assert(isfile(exported)&&isequaln(run.Result.Solution.Values,retained)&&run.FrameSequence==sequence, ...
    'mdemat:build:ScientificWorkbenchPureReplay','Review/export changed the accepted solution or generated a new numerical frame.');
reportFile=fullfile(options.outputDirectory,'scientific-report.json');app.exportReport(reportFile);
scientific=mdemat.utils.io.readRecord(reportFile);
assert(isfield(scientific,'DisplayCapture')&&isequal(scientific.DisplayCapture.UnreachedTimes,.05), ...
    'mdemat:build:ScientificWorkbenchReport','Scientific export omitted unreached observation times.');
portable=mdemat.application.experiment.portableResult(run.Result);
restored=mdemat.application.experiment.restorePortableResult(portable);
assert(isequaln(restored.Details.DisplayFrames,frames),'mdemat:build:ScientificWorkbenchPortable', ...
    'Explicit raw-result roundtrip lost actual retained observation frames.');
worker=run.WorkerInfo;presented=app.InterfaceStatistics.RequestedFramesPresented;app.close();clear guard;drawnow;
clock=tic;while isfolder(worker.SessionDirectory)&&toc(clock)<45,pause(.05);end
assert(~isfolder(worker.SessionDirectory)&&isempty(setxor(timerfindall,beforeTimers))&& ...
    isempty(setxor(findall(groot,'Type','figure'),beforeFigures))&& ...
    strcmp(path,originalPath)&&isequal(rng,originalRng)&&maxNumCompThreads()==originalThreads, ...
    'mdemat:build:ScientificWorkbenchResources','The actual workflow retained owned IPC/graphics/timers or changed caller environment.');
report=struct('Version','1.0.0','Passed',true,'WorkerPID',worker.PID, ...
    'RequestedTimes',requested,'ObservationTimes',observed,'AcceptedSupportTimes',actual, ...
    'RequestedFramesPresented',presented,'CapturedFrames',numel(frames), ...
    'UnreachedTimes',run.FrameCaptureReport.UnreachedTimes, ...
    'DiscreteFourierMaximumError',maxError,'OriginalSolutionUnchanged',true, ...
    'PortableFramesEqual',true,'ScientificCaptureReportPresent',true, ...
    'DesktopAndLaptopScreenshots',true,'Viewports',viewports, ...
    'ResultsViewports',resultViewports,'ResultsFullWidthVerified',true, ...
    'SupplementalViewports',supplemental,'LeafChecks',leafChecks, ...
    'MinimumSummaryHeight',min([desktopResults.ControlBounds.Summary(4),laptopResults.ControlBounds.Summary(4)]), ...
    'IndependentLaptopWindow',laptopEvidence,'OwnedResourcesReclaimed',true);
end

function [settings,results,evidence,supplemental]=captureLaptop(configuration,expected,frames,directory)
% An independent real window avoids exportapp's first-canvas size cache.
% Its results are computed through the public workbench API, never injected.
beforeFigures=findall(groot,'Type','figure');beforeTimers=timerfindall;
originalPath=path;originalRng=rng;originalThreads=maxNumCompThreads();
originalVisibility=get(groot,'DefaultFigureVisible');
app=mdemat.experiments(visible="off");guard=onCleanup(@()releaseViewport(app,beforeFigures));
app.loadConfiguration(configuration);app.selectSettings("display");
app.Figure.WindowState='normal';app.Figure.Units='pixels';
position=app.Figure.Position;app.Figure.Position=[position(1:2),1120,760];
% Remain hidden until the local run has cleared automatic worker warmup.
% Native CLI artists still execute; only their initial visibility is owned.
visibilityGuard=onCleanup(@()set(groot,'DefaultFigureVisible',originalVisibility));
set(groot,'DefaultFigureVisible','off');
run=app.runSelected(queued=false,isolated=false);clear visibilityGuard;
assert(run.State=="COMPLETED"&&isequaln(run.Result.Solution.Values,expected.Solution.Values)&& ...
    isequaln(run.Result.Solution.Time,expected.Solution.Time), ...
    'mdemat:build:LaptopNumericalResult','The real laptop workbench must reproduce the worker accepted solution.');
assert(numel(run.CapturedFrames)==numel(frames), ...
    'mdemat:build:LaptopNodeFrames','The laptop run must retain the complete same requested-node plan.');
for index=1:numel(frames)
    actual=run.CapturedFrames{index};reference=frames{index};
    assert(isequaln(actual.Data.Samples.Values,reference.Data.Samples.Values)&& ...
        isequaln(actual.Data.Time,reference.Data.Time)&& ...
        isequaln(actual.Capture.SourceTimes,reference.Capture.SourceTimes), ...
        'mdemat:build:LaptopNodeFrames','The laptop must display genuine matching samples and accepted supports.');
end
status=app.workerStatus();
assert(~run.WorkerInfo.Isolated&&app.InterfaceStatistics.WorkerPrewarms==0&&status.State=="STOPPED", ...
    'mdemat:build:LaptopWorker','The hidden local viewport run must not start an extra computation process.');
app.Figure.Visible='on';drawnow;
replay=tic;
while app.InterfaceStatistics.RequestedFramesPresented<numel(frames)&&toc(replay)<15,pause(.025);end
assert(app.InterfaceStatistics.RequestedFramesPresented==numel(frames), ...
    'mdemat:build:LaptopReplay','The laptop window must present every retained requested observation.');
settings=captureViewport(app,[1120,760],fullfile(directory,'display-laptop.png'),"settings","plotTimes");
supplemental=captureViewport(app,[1120,760],fullfile(directory,'display-laptop-top.png'),"settings","plot");
results=captureViewport(app,[1120,760],fullfile(directory,'results-laptop.png'),"results");
app.close();clear guard;drawnow;
afterTimers=timerfindall;afterFigures=findall(groot,'Type','figure');afterPath=path;afterRng=rng;
afterVisibility=get(groot,'DefaultFigureVisible');
checks=struct('Timers',isempty(setxor(afterTimers,beforeTimers)), ...
    'Figures',isempty(setxor(afterFigures,beforeFigures)), ...
    'Path',strcmp(afterPath,originalPath),'RNG',isequal(afterRng,originalRng), ...
    'Threads',maxNumCompThreads()==originalThreads, ...
    'FigureVisibility',isequal(afterVisibility,originalVisibility));
diagnostics=struct('Checks',checks,'ExtraTimers',timerRecords(setdiff(afterTimers,beforeTimers)), ...
    'MissingTimers',timerRecords(setdiff(beforeTimers,afterTimers)), ...
    'ExtraFigures',figureRecords(setdiff(afterFigures,beforeFigures)), ...
    'MissingFigures',figureRecords(setdiff(beforeFigures,afterFigures)), ...
    'PathAdded',setdiff(string(strsplit(afterPath,pathsep)),string(strsplit(originalPath,pathsep))), ...
    'PathRemoved',setdiff(string(strsplit(originalPath,pathsep)),string(strsplit(afterPath,pathsep))), ...
    'BeforeRNG',originalRng,'AfterRNG',afterRng,'BeforeThreads',originalThreads, ...
    'AfterThreads',maxNumCompThreads(),'BeforeFigureVisibility',originalVisibility, ...
    'AfterFigureVisibility',afterVisibility, ...
    'BeforeFigureVisibilityClass',class(originalVisibility),'AfterFigureVisibilityClass',class(afterVisibility));
writeBuildEvidence(fullfile(directory,'laptop-resource-diagnostics.json'),diagnostics);
assert(all(structfun(@(value)value,checks)), ...
    'mdemat:build:LaptopResources', ...
    'The independent viewport retained resources or changed its caller environment: %s.',jsonencode(checks));
evidence=struct('FreshWindow',true,'FirstExportViewport',[1120,760], ...
    'AcceptedSolutionExactlyEqual',true,'RequestedFramesExactlyEqual',true, ...
    'ExtraWorkerStarted',false,'OwnedResourcesReclaimed',true);
end

function record=captureViewport(app,requested,file,page,scrollTarget)
% A Position assignment does not prove a usable browser viewport. Inspect
% real editable leaves and every ancestor's clip, as well as the actual PNG.
if nargin<4,page="settings";end
if nargin<5,scrollTarget="";end
if page=="results"
    app.showResults();app.Controls.ResultTabs.SelectedTab=app.Controls.Summary.Parent.Parent;
else
    app.selectSettings("display");
    assert(string(app.Controls.ObservationMode.Value)=="times", ...
        'mdemat:build:VisibleObservationMode','The explicit saved node schedule must select its actual native mode.');
end
app.Figure.WindowState='normal';app.Figure.Units='pixels';
position=app.Figure.Position;app.Figure.Position=[position(1:2),requested];
[directory,name,extension]=fileparts(file);
attempts=struct('ActualPosition',{},'ImageSize',{},'File',{}, ...
    'ControlBounds',{},'LeafChecks',{},'GeometryPassed',{});
for index=1:4
    drawnow;
    if page=="settings"
        scroll(app.Controls.SettingsBody,'top');
        if scrollTarget=="plotTimes",app.Controls.Editor.scrollTo("plotTimes");
        else,app.Controls.Editor.scrollTo();end
    else
        scroll(app.Controls.Summary.Parent,'top');
    end
    % The first web-backed export can still contain the previous paint.
    % All captures use the genuine window; no raster is resized or cropped.
    for paintPass=1:3
        settleFile=fullfile(directory,sprintf('%s-settle%02d-%02d%s',name,index,paintPass,extension));
        exportapp(app.Figure,settleFile);drawnow;pause(.5);drawnow;
    end
    attemptFile=fullfile(directory,sprintf('%s-attempt%02d%s',name,index,extension));
    exportapp(app.Figure,attemptFile);info=imfinfo(attemptFile);
    actual=app.Figure.Position;imageSize=[info.Width,info.Height];
    rootPosition=app.Controls.ExperimentPage.Parent.Position;
    names={'Run','Cancel','Workspace','EditSource','RefreshSource','NewSession','Utilities','MainDeck'};
    if page=="results"
        names=[names,{'ResultTabs','Summary','ResultSource','Views','ViewAngle','PlotView','ExportPlot'}];
    else
        names=[names,{'OptionEditor','TimeInterval','ObservationMode','ObservationCount', ...
            'DisplayPanel','FramePolicyNote'}];
    end
    bounds=struct;inside=true;
    for control=1:numel(names)
        rect=getpixelposition(app.Controls.(names{control}),true);bounds.(names{control})=rect;
        inside=inside&&containsRect([0,0,requested],rect,1)&&all(rect(3:4)>0);
    end
    checks=struct('Page',{},'Viewport',{},'Option',{},'Role',{},'Class',{}, ...
        'Bounds',{},'MinimumSize',{},'MinimumSizeMet',{},'Visible',{}, ...
        'Enabled',{},'Ancestors',{},'ClippedBounds',{},'FullyInsideClips',{}, ...
        'NativeScrollVisible',{},'Passed',{});
    if page=="results"
        % A hidden tab's remembered geometry is not an actual visible page.
        inside=inside&&app.Controls.MainDeck.SelectedTab==app.Controls.ResultsPage&& ...
            bounds.ResultTabs(3)>=bounds.MainDeck(3)-32&&bounds.Summary(4)>=120;
        for control=["Summary","ResultSource","LiveView","CapturedFrame","Replay", ...
                "Views","ViewAngle","PlotView","ShowFigures","CloseWorkerFigures","ExportPlot","ExportSolution"]
            minimum=[64,28];if control=="Summary",minimum=[160,120];end
            checks(end+1)=visibleLeaf(app.Controls.(control),app.Figure,requested,page,"",control,minimum); %#ok<AGROW>
        end
    else
        bounds.SettingsColumn=getpixelposition(app.Controls.SettingsTitle.Parent,true);
        for control=["TimeInterval","ObservationMode","ObservationCount","OptionEditor"]
            rect=bounds.(control);container=bounds.SettingsColumn;
            inside=inside&&rect(1)>=container(1)&&rect(1)+rect(3)<=container(1)+container(3)+1;
        end
        for control=["TimeInterval","ObservationMode","ObservationCount","FramePolicyNote"]
            minimum=[80,24];
            if control=="TimeInterval",minimum=[160,24];
            elseif control=="ObservationMode",minimum=[160,28];
            elseif control=="FramePolicyNote",minimum=[160,28];end
            checks(end+1)=visibleLeaf(app.Controls.(control),app.Figure,requested,page,"",control,minimum); %#ok<AGROW>
        end
        options=["plot","plotTimes"];
        if strlength(scrollTarget)>0,options=scrollTarget;end
        for key=options
            row=app.Controls.Editor.controls(key);
            for role=["Label","Input","Reset"]
                minimum=[80,24];
                if role=="Input",minimum=[80,28];if key=="plotTimes",minimum(1)=160;end
                elseif role=="Reset",minimum=[42,28];end
                checks(end+1)=visibleLeaf(row.(role),app.Figure,requested,page,key,role,minimum); %#ok<AGROW>
            end
        end
    end
    inside=inside&&all([checks.Passed]);
    stable=inside&&bounds.Run(4)>=28&&bounds.Cancel(4)>=28&& ...
        bounds.Run(1)+bounds.Run(3)<=bounds.Cancel(1)+1&&bounds.Workspace(3)>requested(1)/2;
    attempts(index)=struct('ActualPosition',actual,'ImageSize',imageSize,'File',string(attemptFile), ...
        'ControlBounds',bounds,'LeafChecks',checks,'GeometryPassed',stable);
    if stable&&isequal(round(actual(3:4)),requested)&&isequal(imageSize,requested)
        copyfile(attemptFile,file);
        record=struct('File',string(file),'RequestedSize',requested, ...
            'ActualPosition',actual,'ImageSize',imageSize,'Attempts',index, ...
            'AttemptDetails',attempts,'RootGridPosition',rootPosition,'ControlBounds',bounds, ...
            'Page',page,'ScrollTarget',scrollTarget,'LeafChecks',checks);
        return;
    end
    % Retain the same genuine browser and request its viewport again.
    app.Figure.Visible='off';app.Figure.Position=[position(1:2),requested];app.Figure.Visible='on';
end
diagnostic=fullfile(directory,string(name)+"-layout-diagnostics.json");
writeBuildEvidence(diagnostic,struct('Passed',false,'Page',page,'ScrollTarget',scrollTarget, ...
    'RequestedSize',requested,'Attempts',attempts));
error('mdemat:build:ViewportCapture', ...
    'The %d-by-%d %s viewport has clipped/undersized leaves or an incorrect raster. Inspect %s.', ...
    requested(1),requested(2),page,diagnostic);
end

function record=visibleLeaf(component,figure,viewport,page,key,role,minimum)
% Native scroll visibility alone permits a one-pixel sliver. Require its
% complete rectangle to survive all ancestor clips and the figure viewport.
rect=getpixelposition(component,true);clipped=intersectRect(rect,[0,0,viewport]);
visible=isgraphics(component);enabled=true;scrollVisible=true;
if isprop(component,'Visible'),visible=visible&&string(component.Visible)=="on";end
if isprop(component,'Enable'),enabled=string(component.Enable)=="on";end
parents=struct('Class',{},'Bounds',{},'ClipBounds',{},'Visible',{}, ...
    'Scrollable',{},'InScrollView',{},'SelectedTab',{});
parent=component.Parent;fully=containsRect([0,0,viewport],rect,1);
while ~isempty(parent)&&parent~=figure
    bounds=getpixelposition(parent,true);clip=bounds;
    % Native UI containers in this workbench use pixels. InnerPosition
    % excludes a panel border/title where the public property provides it.
    if isprop(parent,'InnerPosition')&&isprop(parent,'Position')&& ...
            (~isprop(parent,'Units')||string(parent.Units)=="pixels")
        inner=parent.InnerPosition;outer=parent.Position;
        if isnumeric(inner)&&numel(inner)==4&&isnumeric(outer)&&numel(outer)==4
            clip=[bounds(1:2)+inner(1:2)-outer(1:2),inner(3:4)];
        end
    end
    shown=true;if isprop(parent,'Visible'),shown=string(parent.Visible)=="on";end
    selected=true;
    if isa(parent,'matlab.ui.container.Tab'),selected=parent.Parent.SelectedTab==parent;end
    scrollable=isprop(parent,'Scrollable')&&string(parent.Scrollable)=="on";
    inScroll=true;if scrollable,inScroll=isInScrollView(parent,component);end
    parents(end+1)=struct('Class',string(class(parent)),'Bounds',bounds, ...
        'ClipBounds',clip,'Visible',shown,'Scrollable',scrollable, ...
        'InScrollView',inScroll,'SelectedTab',selected); %#ok<AGROW>
    visible=visible&&shown&&selected;scrollVisible=scrollVisible&&inScroll;
    fully=fully&&containsRect(clip,rect,1);clipped=intersectRect(clipped,clip);
    parent=parent.Parent;
end
minimumMet=all(isfinite(rect))&&all(rect(3:4)>=minimum);
passed=visible&&minimumMet&&fully&&scrollVisible;
if role=="Input"||role=="Reset",passed=passed&&enabled;end
record=struct('Page',page,'Viewport',viewport,'Option',key,'Role',role,'Class',string(class(component)), ...
    'Bounds',rect,'MinimumSize',minimum,'MinimumSizeMet',minimumMet,'Visible',visible, ...
    'Enabled',enabled,'Ancestors',parents,'ClippedBounds',clipped,'FullyInsideClips',fully, ...
    'NativeScrollVisible',scrollVisible,'Passed',passed);
end
function yes=containsRect(outer,inner,tolerance)
yes=all(isfinite([outer,inner]))&&all(outer(3:4)>=0)&& ...
    inner(1)>=outer(1)-tolerance&&inner(2)>=outer(2)-tolerance&& ...
    inner(1)+inner(3)<=outer(1)+outer(3)+tolerance&& ...
    inner(2)+inner(4)<=outer(2)+outer(4)+tolerance;
end
function value=intersectRect(a,b)
left=max(a(1:2),b(1:2));right=min(a(1:2)+a(3:4),b(1:2)+b(3:4));
value=[left,max(0,right-left)];
end

function records=timerRecords(values)
records=struct('Valid',{},'Name',{},'Running',{});
for index=1:numel(values)
    valid=isvalid(values(index));name="<deleted>";running="unknown";
    if valid,name=string(values(index).Name);running=string(values(index).Running);end
    records(index)=struct('Valid',valid,'Name',name,'Running',running);
end
end
function records=figureRecords(values)
records=struct('Valid',{},'Name',{},'Visible',{});
for index=1:numel(values)
    valid=isgraphics(values(index));name="<deleted>";visible="unknown";
    if valid,name=string(values(index).Name);visible=string(values(index).Visible);end
    records(index)=struct('Valid',valid,'Name',name,'Visible',visible);
end
end

function releaseViewport(app,beforeFigures)
release(app);created=setdiff(findall(groot,'Type','figure'),beforeFigures);
delete(created(isgraphics(created)));
end
function release(app)
if isvalid(app),app.close();end
end
