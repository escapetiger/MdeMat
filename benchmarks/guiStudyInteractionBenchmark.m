function report=guiStudyInteractionBenchmark(options)
%WORKBENCHINTERACTIONBENCHMARK Actual App callbacks, independent of PDE work.
arguments
    options.phase (1,1) string = "before"
    options.outputDirectory (1,1) string = "outputs/checks/gui-interaction"
    options.visible (1,1) string {mustBeMember(options.visible,["on","off"])} = "on"
end
assert(ismember(options.phase,["before","after"]));
transportId="periodicTransportStudy";
if options.phase=="after",transportId="transportStudy";end
if ~isfolder(options.outputDirectory),mkdir(options.outputDirectory);end
figures=findall(groot,'Type','figure');timers=timerfindall;callerPath=path;callerRng=rng;
assert(isempty(timers)||~any(ismember(string({timers.Name}),["MdeMat workbench service","MdeMat experiment"])), ...
    'mdemat:benchmark:WorkbenchBusy','Close existing MdeMat workbenches before this serial benchmark.');
app=mdemat.experiments(visible=options.visible);guard=onCleanup(@()closeApp(app));
p=app.Figure.Position;app.Figure.Position=[p(1:2),1320,900];app.Controls.WorkerThreads.Value=1;
app.enterExperiment();waitReady(app,"");stamp=app.SourceStatus.Stamp;
first=struct('SelectCase',sample("firstCase",@()selectCase(app,"heatExample"),""));
workloads=["caseSelection","sectionCycle","scalarEdit","sameSection","sameCase","sourceProbe","forcedSourceProbe"];
raw=repmat(struct('Workload',"",'Repetition',0,'CallbackSeconds',0,'ReadySeconds',0, ...
    'ReturnStatisticsDelta',struct(),'SettledStatisticsDelta',struct(),'UIComponents',0,'Worker',struct()),0,1);
scalarValues=[.0125,.015,.0175];
for repetition=1:3
    for name=workloads
        app.selectExample("heatExample");app.selectSettings("algorithm");app.Controls.Editor.scrollTo("dt");waitReady(app,"dt");
        values=app.parameters();handles=inputHandles(app);dt=scalarValues(repetition);
        switch name
            case "caseSelection",action=@()caseCycle(app,transportId);target="";
            case "sectionCycle",action=@()sectionCycle(app);target="";
            case "scalarEdit",action=@()editScalar(app,"dt",dt);target="dt";
            case "sameSection",action=@()selectSection(app,"algorithm");target="dt";
            case "sameCase",action=@()app.selectExample("heatExample");target="dt";
            case "sourceProbe",action=@()app.refreshSource();target="dt";
            otherwise,action=@()app.refreshSource(force=true);target="dt";
        end
        item=sample(name,action,target);item.Repetition=repetition;raw(end+1,1)=item; %#ok<AGROW>
        if name=="scalarEdit"
            actual=app.parameters();assert(isfield(actual,'dt')&&isequal(actual.dt,dt));
            actual=rmfield(actual,'dt');if isfield(values,'dt'),values=rmfield(values,'dt');end
            assert(isequaln(actual,values),'mdemat:benchmark:UnrelatedEdit','One edit changed unrelated options.');
        elseif ismember(name,["sameSection","sameCase","sourceProbe","forcedSourceProbe"])
            assert(isequaln(app.parameters(),values)&&sameHandles(handles,inputHandles(app)), ...
                'mdemat:benchmark:RetainedEditor','Unchanged navigation/probe changed values or replaced inputs.');
        end
        assert(isempty(app.Controller)&&app.SourceStatus.Stamp==stamp, ...
            'mdemat:benchmark:UIOnly','Navigation invoked a numerical job or changed saved source.');
    end
end
% Profile is a separate diagnostic workload, excluded from the raw timings.
app.selectExample("heatExample");app.selectSettings("algorithm");app.Controls.Editor.scrollTo("dt");waitReady(app,"dt");
beforeProfile=app.InterfaceStatistics;
profile clear;profile on
editScalar(app,"dt",0.025);sectionCycle(app);app.selectExample("heatExample");app.refreshSource();
profile off
profileInfo=profile('info');save(fullfile(options.outputDirectory,'interaction-profile.mat'),'profileInfo');
functions=profileInfo.FunctionTable;selected=repmat(struct('Name',"",'Calls',0,'Seconds',0,'File',""),0,1);
for k=1:numel(functions)
    f=functions(k);name=string(f.FunctionName);
    if ~isempty(regexp(char(name),'ExperimentApp|OptionEditor|resolveOptions|readOptions|validateRequest|validateOptions|parseParameterRows|sourceFingerprint|refreshExampleCatalog|exampleCatalog|metadataSHA|digest','once'))
        file="";if isfield(f,'FileName'),file=string(f.FileName);end
        selected(end+1,1)=struct('Name',name,'Calls',f.NumCalls,'Seconds',f.TotalTime,'File',file); %#ok<AGROW>
    end
end
if ~isempty(selected),[~,order]=sort([selected.Seconds],'descend');selected=selected(order);end
profileDelta=statisticsDelta(beforeProfile,app.InterfaceStatistics);
summary=repmat(struct('Workload',"",'RawCallbackSeconds',[],'RawReadySeconds',[], ...
    'MedianCallbackSeconds',0,'MedianReadySeconds',0,'MaximumCallbackSeconds',0),numel(workloads),1);
for k=1:numel(workloads)
    rows=raw([raw.Workload]==workloads(k));assert(numel(rows)==3);
    summary(k)=struct('Workload',workloads(k),'RawCallbackSeconds',[rows.CallbackSeconds], ...
        'RawReadySeconds',[rows.ReadySeconds],'MedianCallbackSeconds',median([rows.CallbackSeconds]), ...
        'MedianReadySeconds',median([rows.ReadySeconds]),'MaximumCallbackSeconds',max([rows.CallbackSeconds]));
end
% This diagnostic is outside every timed sample and outside profiling.
selectCase(app,transportId);
request=mdemat.application.experiment.validateRequest(transportId,app.parameters());
semantic=transportSemantics(request.EffectiveParameters,options.phase,transportId);
app.close();clear guard;drawnow;
clock=tic;while ~sameFigures(findall(groot,'Type','figure'),figures)||~isequal(timerfindall,timers)
    assert(toc(clock)<15,'mdemat:benchmark:Cleanup','Owned UI resources did not return to baseline.');pause(.025);drawnow;
end
assert(isequal(path,callerPath)&&isequaln(rng,callerRng),'mdemat:benchmark:Environment','UI timing changed path or RNG.');
report=struct('Schema','MdeMat.workbenchInteractionBenchmark','Version','1.0.0','Phase',options.phase, ...
    'Environment',struct('MATLAB',version,'Release',version('-release'),'Computer',computer, ...
    'Architecture',computer('arch'),'ThreadLimit',maxNumCompThreads()), ...
    'Input',struct('Visible',options.visible,'Viewport',[1320,900],'Repetitions',3, ...
    'CaseCycle',["poissonExample","periodicTransportStudy","heatExample"], ...
    'SectionCycle',["algorithm","physics","study","display","advanced","general"], ...
     'ScalarOption',"dt",'ScalarValues',[.0125,.015,.0175], ...
    'PhaseEntryMap',struct('Before',"periodicTransportStudy",'After',"transportStudy")), ...
    'SemanticCase',semantic, ...
    'FirstCall',first,'Raw',raw,'Summary',summary,'Profile',selected,'ProfileStatisticsDelta',profileDelta, ...
    'Source',struct('Stamp',stamp,'HelperSHA256',fileSHA(string(mfilename('fullpath'))+".m"), ...
    'AppSHA256',fileSHA(string(which('mdemat.application.experiment.ExperimentApp'))), ...
    'EditorSHA256',fileSHA(string(which('mdemat.application.experiment.OptionEditor')))), ...
    'OraclesPassed',true,'NumericalExampleInvoked',false,'CallerResourcesRestored',true, ...
    'TimingScope','CallbackSeconds includes the real App callback and synchronous source/option/capability work. ReadySeconds additionally includes drawnow and bounded complete-card/leaf geometry stabilization; it is not a browser first-paint timestamp. The normal App service clock and automatic worker prewarm remain enabled. Profile is separate and excluded from timings.', ...
    'RowWorkScope','Profiler renderValue/createRow/configure/filter call counts describe MATLAB update work, not a browser repaint counter.', ...
    'ComparisonScope','Use byte-identical helper, workload, machine, MATLAB, threads, viewport and visible mode before/after. Retain raw samples; no PDE-kernel, historical-version or peak-memory claim.');
mdemat.utils.io.writeRecord(fullfile(options.outputDirectory,'interaction.json'),report,createDirectory=true);

    function item=sample(name,action,target)
        before=app.InterfaceStatistics;clock=tic;action();returned=toc(clock);afterReturn=app.InterfaceStatistics;
        waitReady(app,target);ready=toc(clock);
        item=struct('Workload',name,'Repetition',0,'CallbackSeconds',returned,'ReadySeconds',ready, ...
            'ReturnStatisticsDelta',statisticsDelta(before,afterReturn), ...
            'SettledStatisticsDelta',statisticsDelta(before,app.InterfaceStatistics), ...
            'UIComponents',numel(findall(app.Figure)),'Worker',app.workerStatus());
    end
end
function selectCase(app,id)
app.selectExample(id);app.enterExperiment();
end
function caseCycle(app,transportId)
for id=["poissonExample",transportId,"heatExample"],selectCase(app,id);end
end
function sectionCycle(app)
for group=["algorithm","physics","study","display","advanced","general"],selectSection(app,group);end
end
function selectSection(app,group)
app.Controls.Workflow.Value=char(group);callback=app.Controls.Workflow.ValueChangedFcn;callback(app.Controls.Workflow,struct());
end
function editScalar(app,name,value)
row=app.Controls.Editor.controls(name);
if row.Kind=="number",row.Input.Value=value;
else,row.Input.Value=char(mat2str(value,17));end
callback=row.Input.ValueChangedFcn;callback(row.Input,struct());
end
function waitReady(app,target)
clock=tic;last=[];stable=0;
while toc(clock)<8
    drawnow;editor=app.Controls.Editor;names=editor.VisibleNames;
    if strlength(target)==0&&~isempty(names),name=names(1);else,name=target;end
    panel=getpixelposition(editor.Panel,true);geometry=panel;ready=all(panel(3:4)>0);
    if strlength(name)>0
        row=editor.controls(name);card=getpixelposition(row.Panel,true);geometry=[geometry,card];
        ready=ready&&inside(panel,card);
        for role=["Label","Input","Reset"]
            rect=getpixelposition(row.(role),true);geometry=[geometry,rect]; %#ok<AGROW>
            ready=ready&&inside(panel,rect)&&inside(card,rect)&&isInScrollView(editor.ScrollContainer,row.(role));
        end
    end
    if ready&&isequaln(geometry,last),stable=stable+1;elseif ready,stable=1;else,stable=0;end
    if stable>=3,return;end
    last=geometry;pause(.02);
end
error('mdemat:benchmark:Ready','Actual card/leaf geometry did not stabilize: %s.',jsonencode(geometry));
end
function yes=inside(outer,inner)
yes=all(isfinite([outer,inner]))&&all(inner(3:4)>0)&& ...
    all(inner(1:2)>=outer(1:2)-2)&&all(inner(1:2)+inner(3:4)<=outer(1:2)+outer(3:4)+2);
end
function handles=inputHandles(app)
handles=cell(1,numel(app.Controls.Editor.Names));
for k=1:numel(handles),handles{k}=app.Controls.Editor.controls(app.Controls.Editor.Names(k)).Input;end
end
function yes=sameHandles(a,b)
yes=numel(a)==numel(b)&&all(cellfun(@isequal,a,b));
end
function delta=statisticsDelta(before,after)
delta=struct();for name=reshape(string(fieldnames(after)),1,[])
    a=before.(name);b=after.(name);if isnumeric(a)&&isscalar(a)&&isnumeric(b)&&isscalar(b),delta.(name)=b-a;end
end
end
function value=fileSHA(file)
stream=fopen(file,'rb');assert(stream>=0);guard=onCleanup(@()fclose(stream));bytes=fread(stream,Inf,'*uint8'); %#ok<NASGU>
digest=java.security.MessageDigest.getInstance('SHA-256');digest.update(bytes);
value=string(reshape(lower(dec2hex(typecast(digest.digest(),'uint8'),2)).',1,[]));
end
function closeApp(app)
if isvalid(app),app.close();end
end
function yes=sameFigures(a,b)
yes=isempty(setdiff(a,b))&&isempty(setdiff(b,a));
end

function record=transportSemantics(parameters,phase,entry)
canonical=parameters;d=parameters.dimension;
if phase=="before"
    L=parameters.domainLength;modes=parameters.waveModes;velocity=parameters.advection;
    bounds=repmat([-L,L],1,d);if isscalar(modes),modes=repmat(modes,1,d);end
    wave=pi/L*modes;
    canonical=rmfield(canonical,{'domainLength','waveModes','advection'});
else
    assert(parameters.boundary=="periodic"&&parameters.dataPreset=="harmonic"&&parameters.experiment=="space", ...
        'mdemat:benchmark:Physics','The consolidated workflow changed the selected mathematical experiment.');
    bounds=parameters.domainBounds;if isempty(bounds),bounds=repmat([-1,1],1,d);end
    wave=parameters.waveNumbers;if isempty(wave),wave=pi*ones(1,d);end
    velocity=parameters.advection;
    assert(strlength(parameters.outputFile)==0&&strlength(parameters.referenceFile)==0&&~parameters.saveAsRef, ...
        'mdemat:benchmark:Physics','Optional output/reference behavior must remain disabled.');
    canonical=rmfield(canonical,{'boundary','dataPreset','experiment','domainBounds','waveNumbers','advection','outputFile','referenceFile','saveAsRef'});
    if isfield(canonical,'plotInterval')
        assert(isempty(canonical.plotInterval),'mdemat:benchmark:Physics','The additional observation interval must remain omitted.');
        canonical=rmfield(canonical,'plotInterval');
    end
end
if isscalar(velocity),velocity=repmat(velocity,1,d);end
canonical.PhysicalDomainBounds=reshape(bounds,1,[]);
canonical.PhysicalWaveNumbers=reshape(wave,1,[]);
canonical.PhysicalVelocity=reshape(velocity,1,[]);
record=struct('BeforeEntry',"periodicTransportStudy",'AfterEntry',"transportStudy",'ActualEntry',entry, ...
    'NativeEffectiveParameters',parameters,'CanonicalParameters',orderfields(canonical), ...
    'NormalizationRules',"Preserve every common option. Resolve old L/modes and new optional bounds/wave numbers into actual physical vectors. Require fixed periodic/harmonic/space selectors and disabled extra reference/output controls; empty plotInterval is observational only. Exact canonical isequaln is required before any speed comparison.", ...
    'AdditionalDiagnosticOutsideTimingAndProfile',true);
end
