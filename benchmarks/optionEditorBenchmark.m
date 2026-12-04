function report=optionEditorBenchmark(options)
%OPTIONEDITORBENCHMARK Measure cached navigation and real typed callbacks.
%   This controlled UI-only benchmark compares filtering retained controls
%   with deliberately recreating identical controls. It is not a measurement
%   of a historical GUI version or numerical solver throughput. No numerical
%   example is invoked, and no worker or service timer is started.
arguments
    options.example (1,1) string = "transportStudy"
    options.visible (1,1) string {mustBeMember(options.visible,["on","off"])} = "off"
    options.outputFile (1,1) string = ""
    options.overwrite (1,1) logical = false
end
baseline=findall(groot,'Type','figure');timers=timerfindall();previous=get(groot,'CurrentFigure');
if ~isempty(timers)
    assert(~any(ismember(string({timers.Name}),["MdeMat workbench service","MdeMat experiment"])), ...
        'mdemat:benchmark:WorkbenchBusy','Close active MdeMat workbenches before this serial UI benchmark.');
end
restore=onCleanup(@()restoreCurrent(previous)); %#ok<NASGU>
definition=mdemat.application.experiment.exampleDefinition(options.example);
assert(definition.Runnable,'mdemat:benchmark:SourceContract','The actual source contract must be valid.');
source=string(which('mdemat.application.experiment.OptionEditor'));sourceSHA=hashFile(source);
window=uifigure('Visible',options.visible,'Name','MdeMat typed-editor benchmark', ...
    'Position',[40,40,1050,780],'UserData',0);
windowGuard=onCleanup(@()closeFigure(window)); %#ok<NASGU>
parent=uigridlayout(window,[1,1],'Padding',12);groups=["algorithm","physics","display"];repetitions=3;
clock=tic;editor=createEditor(parent,definition,window);drawnow nocallbacks
firstCreate=toc(clock);editorGuard=onCleanup(@()closeEditor(editor)); %#ok<NASGU>
names=editor.Names;controls=cell(size(names));
for index=1:numel(names),controls{index}=editor.controls(names(index)).Input;end
ownedComponents=numel(findall(editor.Panel));
% Warm first calls are reported separately instead of clearing MATLAB state.
firstSwitch=visitGroups(editor,groups);enumName=findEnum(editor);row=editor.controls(enumName);
choice=row.ChoiceValues{end};firstEnum=editEnum(editor,enumName,numel(row.ChoiceIds));
assert(isequaln(editor.parameters().(enumName),choice),'mdemat:benchmark:CallbackValue','The real dropdown callback changed its mathematical value.');
cached=zeros(1,repetitions);callbacks=cached;recreated=cached;componentCounts=zeros(repetitions,2);
for repetition=1:repetitions
    explicit=editor.parameters();
    cached(repetition)=visitGroups(editor,groups);
    assert(isequaln(editor.parameters(),explicit),'mdemat:benchmark:NavigationValue','Filtering changed an explicit numerical option.');
    for index=1:numel(names)
        assert(isequal(editor.controls(names(index)).Input,controls{index}), ...
            'mdemat:benchmark:ControlRebuilt','Cached navigation replaced an actual input control.');
    end
    before=window.UserData;row=editor.controls(enumName);
    selected=1+mod(repetition,numel(row.ChoiceIds));expected=row.ChoiceValues{selected};
    callbacks(repetition)=editEnum(editor,enumName,selected);
    assert(window.UserData==before+1&&isequaln(editor.parameters().(enumName),expected), ...
        'mdemat:benchmark:CallbackValue','One dropdown edit must produce exactly one typed change.');
    componentCounts(repetition,1)=numel(findall(editor.Panel));
    clock=tic;
    for group=groups
        probe=createEditor(parent,definition,window);probeGuard=onCleanup(@()closeEditor(probe));
        probe.setFilter(group);drawnow nocallbacks
        assert(isempty(fieldnames(probe.parameters())),'mdemat:benchmark:InventedOverride','Recreated defaults became explicit.');
        componentCounts(repetition,2)=numel(findall(probe.Panel));
        delete(probe);clear probeGuard
    end
    recreated(repetition)=toc(clock);
    assert(numel(findall(editor.Panel))==ownedComponents&&isequal(timerfindall(),timers), ...
        'mdemat:benchmark:ResourceGrowth','Navigation or typed editing added resources.');
end
assert(all(componentCounts(:)==ownedComponents),'mdemat:benchmark:ResourceCount','Compared editors do not own the same control graph.');
closeEditor(editor);clear editorGuard
closeFigure(window);clear windowGuard
assert(sameFigures(findall(groot,'Type','figure'),baseline)&&isequal(timerfindall(),timers), ...
    'mdemat:benchmark:ResourceLeak','The benchmark did not restore caller resources.');
current=mdemat.application.experiment.exampleDefinition(options.example);
assert(current.Source.SHA256==definition.Source.SHA256&& ...
    current.Source.DefaultSHA256==definition.Source.DefaultSHA256&&hashFile(source)==sourceSHA, ...
    'mdemat:benchmark:SourceChanged','Reject timings after a source/default change.');
report=struct('Schema','MdeMat.optionEditorBenchmark','Version','1.0.0', ...
    'Environment',struct('MATLAB',version,'Release',version('-release'), ...
    'Computer',computer,'Architecture',computer('arch'),'ThreadLimit',maxNumCompThreads()), ...
    'Input',struct('Example',options.example,'Groups',groups,'Repetitions',repetitions, ...
    'Visible',options.visible,'ParameterCount',numel(names),'EnumOption',enumName), ...
    'Source',struct('EntrySHA256',definition.Source.SHA256,'DefaultSHA256',definition.Source.DefaultSHA256,'EditorSHA256',sourceSHA), ...
    'FirstCreateSeconds',firstCreate,'FirstGroupCycleSeconds',firstSwitch,'FirstEnumCallbackSeconds',firstEnum, ...
    'CachedGroupCycle',timings(cached),'EnumCallback',timings(callbacks),'ForcedRecreatedGroupCycle',timings(recreated), ...
    'Resources',struct('OwnedUIComponents',ownedComponents,'RawComponentCounts',componentCounts, ...
    'CountColumns',{{'CachedEditor','RecreatedEditor'}},'StableInputHandles',true,'CallerFiguresAndTimersRestored',true), ...
    'ComparisonScope','Synthetic implementation comparison: retain/filter the actual control graph versus explicitly destroy/recreate the same graph for each selected group. This does not claim that a historical MdeMat version used the recreated path.', ...
    'TimingScope','Three serial tic/toc samples after separate first calls. Group cycles and enum callbacks include drawnow nocallbacks. Source/schema discovery, resource identity assertions and numerical algorithms are not timed.', ...
    'MemoryScope','Counts of owned UI components only. No byte allocation, process peak memory or numerical-array memory reduction is measured.', ...
    'OraclesPassed',true,'NumericalExampleInvoked',false,'HistoricalVersionSpeedupClaimed',false,'PdeKernelSpeedupClaimed',false);
assert(mdemat.utils.base.isPlainValue(report),'mdemat:benchmark:PlainReport','Timings must be portable data.');
if strlength(options.outputFile)>0
    mdemat.utils.io.writeRecord(options.outputFile,report,createDirectory=true,overwrite=options.overwrite);
end
end

function editor=createEditor(parent,definition,window)
editor=mdemat.application.experiment.OptionEditor(parent,changedFcn=@(~,change)countChange(window,change));
editor.Panel.Layout.Row=1;editor.Panel.Layout.Column=1;
parent.RowHeight={'1x'};parent.ColumnWidth={'1x'};
editor.configure(definition,struct(),definition.SourceDefaults,struct(),inherited=definition.SourceDefaults);
end
function countChange(window,change)
assert(change.Valid,'mdemat:benchmark:InvalidEdit','The selected native enum must remain valid.');
window.UserData=window.UserData+1;
end
function seconds=visitGroups(editor,groups)
clock=tic;
for group=groups,editor.setFilter(group);drawnow nocallbacks;end
seconds=toc(clock);
end
function seconds=editEnum(editor,name,index)
row=editor.controls(name);clock=tic;row.Input.Value=row.ChoiceIds{index};
callback=row.Input.ValueChangedFcn;callback(row.Input,struct());drawnow nocallbacks
seconds=toc(clock);
end
function name=findEnum(editor)
name="";
for key=editor.Names
    row=editor.controls(key);
    if row.Kind=="dropdown"&&numel(row.ChoiceIds)>=2&&all(~cellfun(@isempty,row.ChoiceValues))
        name=key;return;
    end
end
assert(strlength(name)>0,'mdemat:benchmark:NoEnum','Choose an example with a real scalar enum having two choices.');
end
function value=timings(raw)
value=struct('RawSeconds',raw,'MedianSeconds',median(raw),'MinimumSeconds',min(raw),'MaximumSeconds',max(raw));
end
function value=hashFile(file)
stream=fopen(file,'rb');assert(stream>=0,'mdemat:benchmark:SourceRead','Cannot read editor source.');
guard=onCleanup(@()fclose(stream));bytes=fread(stream,Inf,'*uint8'); %#ok<NASGU>
hash=java.security.MessageDigest.getInstance('SHA-256');hash.update(bytes);
value=string(reshape(lower(dec2hex(typecast(hash.digest(),'uint8'),2)).',1,[]));
end
function closeEditor(editor)
if isvalid(editor),delete(editor);end
end
function closeFigure(figure)
if isgraphics(figure),delete(figure);end
end
function yes=sameFigures(first,second)
yes=isempty(setdiff(first,second))&&isempty(setdiff(second,first));
end
function restoreCurrent(previous)
if isempty(previous)||isgraphics(previous,'figure'),set(groot,'CurrentFigure',previous);end
end
