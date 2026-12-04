classdef TestOptionEditor < matlab.unittest.TestCase
    % Typed UI controls preserve genuine overrides and mathematical data.
    methods (Test)
        function nativeKindsHaveDirectControlsWithoutMaterializingDefaults(test)
            [editor,definition]=makeEditor(test);
            editor.configure(definition);
            test.verifyEmpty(fieldnames(editor.parameters()));
            test.verifyEqual(editor.controls("integrator").Kind,"dropdown");
            test.verifyEqual(editor.controls("dimension").Kind,"dropdown");
            test.verifyEqual(editor.controls("methods").Kind,"multiselect");
            test.verifyEqual(editor.controls("plot").Kind,"logical");
            test.verifyEqual(editor.controls("resolution").Kind,"number");
            test.verifyEqual(editor.controls("dt").Kind,"text");
            test.verifyEqual(editor.controls("operatorA").Kind,"json");
            test.verifyEqual(editor.controls("runTests").Kind,"json");
            test.verifyEqual(editor.controls("tau0").Kind,"text");
            test.verifyEqual(string(editor.controls("dimension").Input.Items),["1","2","3"]);
            test.verifyEqual(string(editor.controls("methods").Input.Items),["be","exrk4","sdirk2"]);
            test.verifyEqual(string(editor.controls("resolution").Source.Text),"Default");
            test.verifyEqual(string(editor.controls("resolution").Reset.Enable),"off");
        end
        function enumAndLogicalCallbacksCreateActualTypedOverrides(test)
            [editor,definition,figure]=makeEditor(test);editor.configure(definition);
            row=editor.controls("dimension");row.Input.Value=row.ChoiceIds{3};fire(row.Input);
            test.verifyEqual(editor.parameters().dimension,3);
            row=editor.controls("integrator");row.Input.Value=row.ChoiceIds{2};fire(row.Input);
            test.verifyEqual(editor.parameters().integrator,"sdirk2");
            row=editor.controls("plot");row.Input.Value=true;fire(row.Input);
            test.verifyTrue(editor.parameters().plot);
            row=editor.controls("methods");row.Input.Value=row.ChoiceIds([1,2]);fire(row.Input);
            test.verifyEqual(editor.parameters().methods,["be","exrk4"]);
            test.verifyEqual(editor.SelectedName,"methods");test.verifyEqual(editor.ChangedKey,"methods");
            changes=figure.UserData;test.verifyNumElements(changes,4);
            test.verifyTrue(all(cellfun(@(change)change.Valid,changes)));
            test.verifyEqual(changes{1}.Value,3);
        end
        function aCoupledEditCommitsOnceAndARejectedBatchCannotPartiallyApply(test)
            [editor,definition,figure]=makeEditor(test);editor.configure(definition);
            input=editor.controls("resolution").Input;
            editor.setValues(struct('resolution',20,'dt',.01));
            changes=figure.UserData;test.verifyNumElements(changes,1);
            test.verifyEqual(changes{1}.Action,"editValues");test.verifyTrue(changes{1}.Valid);
            test.verifyEqual(editor.parameters(),struct('resolution',20,'dt',.01));
            test.verifyEqual(editor.controls("resolution").Input,input);
            before=editor.snapshot();
            test.verifyError(@()editor.setValues(struct('resolution',24,'dt',-.1)), ...
                'mdemat:experiment:InvalidParameter');
            test.verifyEqual(editor.snapshot(),before);test.verifyNumElements(figure.UserData,1);
        end
        function valueColumnsAndNumericTextAlignmentAreUniform(test)
            [editor,definition]=makeEditor(test);editor.configure(definition);
            expected=mdemat.application.experiment.OptionEditor.columnWidths();
            for name=editor.Names
                row=editor.controls(name);test.verifyEqual(row.Layout.ColumnWidth,expected,name);
                test.verifyEqual(row.Input.Layout.Column,2,name);
                if row.Kind=="number",test.verifyEqual(string(row.Input.HorizontalAlignment),"left",name);end
            end
            test.verifyEmpty(editor.controls("plot").Input.Text);
            control=editor.controls("dt").Input;
            editor.setFilter("algorithm",hidden="dt");test.verifyFalse(ismember("dt",editor.VisibleNames));
            editor.setFilter("algorithm");test.verifyTrue(ismember("dt",editor.VisibleNames));
            test.verifyEqual(editor.controls("dt").Input,control);
        end
        function explicitEqualDefaultsAndEmptyValuesResetToFileInheritance(test)
            [editor,definition]=makeEditor(test);inherited=definition.SourceDefaults;
            inherited.finalTime=.4;effective=inherited;origins=struct('finalTime',"file");
            editor.configure(definition,struct(),effective,origins,inherited=inherited);
            test.verifyEqual(string(editor.controls("finalTime").Source.Text),"Options file");
            editor.setValue("finalTime",.4);editor.setValue("dt",[]);
            values=editor.parameters();test.verifyEqual(values.finalTime,.4);
            test.verifyTrue(isfield(values,'dt'));test.verifyEmpty(values.dt);
            test.verifyEqual(string(editor.controls("finalTime").Source.Text),"Edited");
            editor.reset("finalTime");test.verifyFalse(isfield(editor.parameters(),'finalTime'));
            test.verifyEqual(editor.controls("finalTime").Input.Value,.4);
            test.verifyTrue(isfield(editor.parameters(),'dt'));
        end
        function nullableEnumKeepsItsExplicitAutomaticChoiceAfterSelection(test)
            [editor,definition]=makeEditor(test);index=find([definition.Parameters.Name]=="integrator",1);
            definition.Parameters(index).NativeType="";definition.Parameters(index).AllowEmpty=true;definition.Parameters(index).Default=[];
            definition.Source.Parameters(index).Type="";definition.Source.Parameters(index).Dimensions="";
            definition.Source.Parameters(index).Choices=[]; % Native objects are not constrained by GUI menu labels.
            definition.SourceDefaults.integrator=[];editor.configure(definition);
            row=editor.controls("integrator");control=row.Input;
            select=find(cellfun(@(value)isequaln(value,"sdirk2"),row.ChoiceValues),1);
            row.Input.Value=row.ChoiceIds{select};fire(row.Input);test.verifyEqual(editor.parameters().integrator,"sdirk2");
            row=editor.controls("integrator");select=find(cellfun(@isempty,row.ChoiceValues),1);test.assertNotEmpty(select);
            row.Input.Value=row.ChoiceIds{select};fire(row.Input);
            test.verifyTrue(isfield(editor.parameters(),'integrator'));test.verifyEmpty(editor.parameters().integrator);
            test.verifyEqual(row.Input,control);test.verifyEqual(string(row.Source.Text),"Edited");
            editor.reset("integrator");test.verifyFalse(isfield(editor.parameters(),'integrator'));
            definition.Parameters(index).Default="sdirk2";definition.SourceDefaults.integrator="sdirk2";
            editor.configure(definition,struct(),definition.SourceDefaults,struct());
            row=editor.controls("integrator");automatic=find(cellfun(@isempty,row.ChoiceValues),1);
            test.assertNotEmpty(automatic);test.verifyFalse(isfield(editor.parameters(),'integrator'));
            row.Input.Value=row.ChoiceIds{automatic};fire(row.Input);
            test.verifyTrue(isfield(editor.parameters(),'integrator'));test.verifyEmpty(editor.parameters().integrator);
        end
        function actualEmptyMethodSelectionsDisplayTheirFiniteChoicesWithoutOverrides(test)
            [editor,~]=makeEditor(test);
            for id=["protheroRobinsonExample","protheroRobinsonConvergenceStudy","vanDerPolExample","heatEquationExample"]
                definition=mdemat.application.experiment.exampleDefinition(id);
                editor.configure(definition);row=editor.controls("methods");
                item=definition.Parameters([definition.Parameters.Name]=="methods");
                test.assertNotEmpty(item.Choices,id);test.verifyEqual(row.Kind,"multiselect",id);
                test.verifyEqual(string(row.Input.Items),reshape(string(item.Choices),1,[]),id);
                test.verifyEmpty(row.Input.Value,id);test.verifyFalse(isfield(editor.parameters(),'methods'),id);
                test.verifyEqual(string(row.Source.Text),"Default",id);
                test.verifySubstring(string(row.Help.Text),"[] runs all listed methods",id);
                % Source-adjacent JSON uses []. A renderer must also accept
                % that raw empty representation without comparing numeric
                % [] with textual choices or changing the native contract.
                definition.Parameters([definition.Parameters.Name]=="methods").Default=[];
                editor.configure(definition);test.verifyEmpty(editor.controls("methods").Input.Value,id);
                test.verifyEmpty(fieldnames(editor.parameters()),id);
            end
        end
        function switchingGroupsAndRefreshingValuesRetainsTheActualControls(test)
            [editor,definition]=makeEditor(test);editor.configure(definition);
            control=editor.controls("resolution").Input;enum=editor.controls("integrator").Input;
            for k=1:3
                editor.setFilter("physics");test.verifyFalse(ismember("resolution",editor.VisibleNames));
                editor.setFilter("algorithm","resolution");test.verifyEqual(editor.VisibleNames,"resolution");
                test.verifyEqual(editor.controls("resolution").Input,control);
            end
            definition.Parameters([definition.Parameters.Name]=="resolution").Default=24;
            definition.SourceDefaults.resolution=24;
            editor.configure(definition,struct(),definition.SourceDefaults,struct());
            test.verifyEqual(editor.controls("resolution").Input,control);test.verifyEqual(control.Value,24);
            test.verifyEqual(editor.controls("integrator").Input,enum);
            test.verifyEmpty(fieldnames(editor.parameters()));
        end
        function revisitingARecipeReusesOnlyWidgetsAndReadsItsCurrentValuesAndValidator(test)
            [editor,definition]=makeEditor(test);editor.configure(definition);
            input=editor.controls("resolution").Input;editor.setValue("resolution",20);
            other=singleOptionDefinition("otherScalar","otherRecipe",7);
            editor.configure(other);otherInput=editor.controls("otherScalar").Input;
            test.verifyTrue(isgraphics(input));test.verifyEqual(string(input.Enable),"off");
            test.verifyError(@()editor.controls("resolution"),'mdemat:experiment:UnknownParameter');
            test.verifyEmpty(fieldnames(editor.parameters()));
            position=find([definition.Parameters.Name]=="resolution",1);
            definition.Parameters(position).Description="Current grid size; no saved recipe state.";
            definition.Source.Parameters(position).Maximum=20;
            inherited=definition.SourceDefaults;inherited.resolution=18;
            editor.configure(definition,struct(),inherited,struct('resolution',"file"),inherited=inherited);
            row=editor.controls("resolution");test.verifyEqual(row.Input,input);
            test.verifyEqual(row.Input.Value,18);test.verifyEqual(string(row.Source.Text),"Options file");
            test.verifySubstring(string(row.Input.Tooltip),"Current grid size");
            test.verifySubstring(string(row.Help.Tooltip),"Current grid size");
            test.verifyEmpty(fieldnames(editor.parameters()));
            test.verifyError(@()editor.setValues(struct('resolution',21)),'mdemat:experiment:InvalidParameter');
            stats=editor.resourceStatistics();
            test.verifyEqual(input.Value,18);test.verifyGreaterThan(stats.ReusedCards,0);
            % A real source revision destroys removed controls and clears
            % inactive widgets, instead of reintroducing an old declaration.
            definition.Parameters(position)=[];definition.Source.Parameters(position)=[];
            definition.SourceDefaults=rmfield(definition.SourceDefaults,'resolution');
            editor.configure(definition);
            test.verifyFalse(isgraphics(input));test.verifyFalse(isgraphics(otherInput));
            stats=editor.resourceStatistics();test.verifyEqual(stats.CachedCards,0);
            test.verifyFalse(ismember("resolution",editor.Names));
        end
        function inactiveWidgetStorageIsBoundedHiddenAndOwnedByTheEditor(test)
            [editor,~]=makeEditor(test);stats=editor.resourceStatistics();capacity=stats.CacheCapacity;
            controls=gobjects(1,capacity+5);
            for index=1:numel(controls)
                name="sampleCount"+index;definition=singleOptionDefinition(name,"recipe"+index,index);
                editor.configure(definition);controls(index)=editor.controls(name).Input;
                stats=editor.resourceStatistics();test.verifyLessThanOrEqual(stats.CachedCards,capacity);
                test.verifyEqual(stats.ActiveCards,1);test.verifyEmpty(fieldnames(editor.parameters()));
            end
            stats=editor.resourceStatistics();test.verifyEqual(stats.CachedCards,capacity);
            test.verifyGreaterThan(stats.EvictedCards,0);test.verifyFalse(isgraphics(controls(1)));
            test.verifyEqual(string(controls(end-1).Enable),"off");
            inactive=ancestor(controls(end-1),'uipanel');
            test.verifyEqual(string(inactive.Visible),"off");
            test.verifyEqual(inactive.Layout.Row,1);test.verifyEqual(inactive.Layout.Column,1);
            reset=findall(inactive,'Type','uibutton');test.assertNumElements(reset,1);
            test.verifyEqual(string(reset.Enable),"off");
            test.verifyNumElements(editor.ScrollContainer.RowHeight,numel(editor.Names));
            editor.setTheme(struct('Panel',[.92,.94,.96]));
            definition=singleOptionDefinition("sampleCount"+(numel(controls)-1), ...
                "recipe"+(numel(controls)-1),99);
            editor.configure(definition);test.verifyEqual(editor.controls(definition.Parameters.Name).Input,controls(end-1));
            test.verifyEqual(controls(end-1).Value,99);test.verifyEqual(string(controls(end-1).Enable),"on");
            test.verifyEqual(controls(end-1).BackgroundColor,[.92,.94,.96]);
            panel=editor.Panel;delete(editor);test.verifyFalse(isgraphics(panel));
            test.verifyFalse(any(isgraphics(controls)));
        end
        function invalidTextSurvivesSourceRefreshAndCanBeRepairedInPlace(test)
            [editor,definition,figure]=makeEditor(test);editor.configure(definition);
            row=editor.controls("dt");row.Input.Value='sin(1)';fire(row.Input);
            test.verifyTrue(editor.hasInvalidDraft());test.verifyFalse(figure.UserData{end}.Valid);
            test.verifyError(@()editor.parameters(),'mdemat:experiment:ParameterRows');
            saved=editor.snapshot();definition.Parameters([definition.Parameters.Name]=="resolution").Default=18;
            definition.SourceDefaults.resolution=18;
            editor.configure(definition,saved.Explicit,definition.SourceDefaults,struct(),preserveDraft=true);
            test.verifyEqual(editor.controls("dt").Input,row.Input);test.verifyEqual(row.Input.Value,'sin(1)');
            row.Input.Value='0.01';fire(row.Input);
            test.verifyFalse(editor.hasInvalidDraft());test.verifyEqual(editor.parameters().dt,.01);
            test.verifyFalse(isfield(editor.parameters(),'resolution'));
        end
        function structuredJsonKeepsCellOrientationAndOneScalarEvent(test)
            [editor,definition,figure]=makeEditor(test);editor.configure(definition);
            matrix={'left','right';'right','left'};editor.setValue("operatorA",matrix);
            test.verifyEqual(editor.parameters().operatorA,matrix);
            change=figure.UserData{end};test.verifySize(change,[1,1]);test.verifyEqual(change.Value,matrix);
            editor.setValue("runTests",struct('Time',false,'Space',true));
            test.verifyEqual(editor.parameters().runTests,struct('Time',false,'Space',true));
            editor.setValue("tau0",Inf);test.verifyEqual(editor.parameters().tau0,Inf);
            test.verifySubstring(string(editor.controls("tau0").Input.Value),'"Inf"');
        end
        function aRemovedOverrideIsVisibleAndResetRepairsTheSourceConflict(test)
            [editor,definition]=makeEditor(test);editor.configure(definition,struct('resolution',12));
            definition.Parameters([definition.Parameters.Name]=="resolution")=[];
            definition.Source.Parameters([definition.Source.Parameters.Name]=="resolution")=[];
            definition.SourceDefaults=rmfield(definition.SourceDefaults,'resolution');
            editor.configure(definition,struct('resolution',12),definition.SourceDefaults,struct(),preserveDraft=true);
            editor.setFilter("advanced");test.verifyTrue(ismember("resolution",editor.VisibleNames));
            test.verifyError(@()editor.parameters(),'mdemat:experiment:ParameterRows');
            test.verifyEqual(string(editor.controls("resolution").Input.Enable),"off");
            editor.reset("resolution");test.verifyEmpty(fieldnames(editor.parameters()));
            test.verifyFalse(ismember("resolution",editor.Names));
        end
        function sectionResetAndDraftRestorationPreserveOtherScientificValues(test)
            [editor,definition]=makeEditor(test);editor.configure(definition);
            editor.setValue("finalTime",.5);editor.setValue("resolution",20);
            clean=editor.snapshot();row=editor.controls("dt");input=row.Input;cleanText=input.Value;
            row.Input.Value='invalid';fire(row.Input);saved=editor.snapshot();
            editor.resetGroup("algorithm");test.verifyFalse(editor.hasInvalidDraft());
            test.verifyEqual(editor.parameters(),struct('finalTime',.5));
            editor.restoreDraft(saved);test.verifyTrue(editor.hasInvalidDraft());
            test.verifyEqual(editor.controls("dt").Input.Value,'invalid');
            test.verifyEqual(editor.controls("dt").Input,input);
            editor.restoreDraft(clean);test.verifyFalse(editor.hasInvalidDraft());
            test.verifyEqual(editor.controls("dt").Input.Value,cleanText);
            test.verifyEqual(editor.parameters(),struct('finalTime',.5,'resolution',20));
            editor.restoreDraft(saved);test.verifyTrue(editor.hasInvalidDraft());
            test.verifyEqual(editor.controls("dt").Input.Value,'invalid');
            editor.reset("dt");test.verifyEqual(editor.parameters().resolution,20);
            test.verifyEqual(editor.parameters().finalTime,.5);
        end
        function multipleInheritedFieldsRefreshWithoutCreatingExplicitOverrides(test)
            [editor,definition]=makeEditor(test);editor.configure(definition);
            inherited=definition.SourceDefaults;inherited.resolution=24;inherited.finalTime=.4;inherited.dt=.01;
            origins=struct('resolution',"file",'finalTime',"file",'dt',"file");
            editor.configure(definition,struct(),inherited,origins,inherited=inherited);
            test.verifyEmpty(fieldnames(editor.parameters()));
            test.verifyEqual(editor.controls("resolution").Input.Value,24);
            test.verifyEqual(editor.controls("finalTime").Input.Value,.4);
            row=editor.controls("dt");values=mdemat.application.experiment.parseParameterRows(definition, ...
                {'dt',char(string(row.Input.Value)),'file'});
            test.verifyEqual(values.dt,.01);test.verifyEqual(string(row.Source.Text),"Options file");
        end
        function nativeValidatorRevisionInvalidatesTheActualControlDescriptor(test)
            [editor,definition]=makeEditor(test);definition.SourceStamp="same-observed-catalog";
            definition.Source.SchemaSHA256="finite-native-contract";editor.configure(definition);
            row=editor.controls("finalTime");control=row.Input;other=editor.controls("resolution").Input;
            test.verifyEqual(row.Kind,"number");
            index=find([definition.Source.Parameters.Name]=="finalTime",1);
            definition.Source.Parameters(index).Validators="mustBeReal";
            definition.Source.SchemaSHA256="nonfinite-native-contract";
            editor.configure(definition);test.verifyEqual(editor.controls("finalTime").Kind,"text");
            test.verifyFalse(isgraphics(control));test.verifyEqual(editor.controls("resolution").Input,other);
            editor.setValue("finalTime",Inf);test.verifyEqual(editor.parameters().finalTime,Inf);
            % A small fixture without a digest must use its actual native
            % declarations rather than reuse the old catalog token.
            definition.Source=rmfield(definition.Source,'SchemaSHA256');editor.configure(definition);
            definition.Source.Parameters(index).Validators="mustBeReal,mustBeFinite";
            editor.configure(definition);test.verifyEqual(editor.controls("finalTime").Kind,"number");
        end
        function anUnrelatedEditKeepsUncommittedTextAndNativeControlState(test)
            [editor,definition]=makeEditor(test);editor.configure(definition);
            row=editor.controls("dt");input=row.Input;input.Value='0.';
            editor.setValue("resolution",20);
            editor.configure(definition,editor.parameters(),struct(),struct(),preserveDraft=true);
            editor.setEnabled(true);test.verifyEqual(input.Value,'0.');
            editor.setEnabled(false);editor.setEnabled(true);test.verifyEqual(input.Value,'0.');
            test.verifyEqual(editor.controls("dt").Input,input);
            test.verifyFalse(isfield(editor.parameters(),'dt'));test.verifyEqual(editor.parameters().resolution,20);
        end
        function disablingAndDeletingOwnsOnlyTheEditorResources(test)
            before=timerfindall();[editor,definition,figure]=makeEditor(test);editor.configure(definition);
            unrelated=uilabel(figure,'Text','Independent resource');editor.setEnabled(false);
            test.verifyEqual(string(editor.controls("resolution").Input.Enable),"off");
            editor.setEnabled(true);test.verifyEqual(string(editor.controls("resolution").Input.Enable),"on");
            panel=editor.Panel;delete(editor);test.verifyFalse(isgraphics(panel));
            test.verifyTrue(isgraphics(unrelated));test.verifyEqual(timerfindall(),before);
        end
        function aBareHolderFillsItsViewportAndKeepsRealLeafControlsReadable(test)
            figure=uifigure('Visible','on','Position',[20,20,960,400]);test.addTeardown(@()deleteFigure(figure));
            holder=uipanel(figure,'BorderType','none','Position',[10,10,920,350]);
            editor=mdemat.application.experiment.OptionEditor(holder);test.addTeardown(@()deleteEditor(editor));
            editor.configure(typedDefinition());editor.setFilter("display");
            awaitEditorLayout(test,editor,holder,["plot","plotTimes"]);
            panel=getpixelposition(editor.Panel,true);available=getpixelposition(holder,true);
            test.verifyGreaterThanOrEqual(panel(3),available(3)-2);test.verifyGreaterThanOrEqual(panel(4),available(4)-2);
            input=editor.controls("plotTimes").Input;test.verifyGreaterThan(input.Position(3),400);
            verifyReadableRow(test,editor,"plot");verifyReadableRow(test,editor,"plotTimes");
            holder.Position=[10,10,720,350];awaitEditorLayout(test,editor,holder,["plot","plotTimes"]);
            test.verifyEqual(editor.controls("plotTimes").Input,input);test.verifyGreaterThan(input.Position(3),300);
            verifyReadableRow(test,editor,"plot");verifyReadableRow(test,editor,"plotTimes");
            host=editor.Panel.Parent;delete(editor);test.verifyFalse(isgraphics(host));test.verifyTrue(isgraphics(holder));
        end
        function nativeGridScrollingReachesBothCardsAndEditingKeepsItsLocation(test)
            figure=uifigure('Visible','on','Position',[20,20,800,250]);test.addTeardown(@()deleteFigure(figure));
            holder=uipanel(figure,'BorderType','none','Position',[10,10,760,170]);
            editor=mdemat.application.experiment.OptionEditor(holder);test.addTeardown(@()deleteEditor(editor));definition=typedDefinition();
            editor.configure(definition);editor.setFilter("display");awaitEditorLayout(test,editor,holder,"plot");
            editor.scrollTo();awaitEditorLayout(test,editor,holder,"plot");
            test.verifyEqual(string(editor.Panel.Scrollable),"off");
            test.verifyClass(editor.ScrollContainer,'matlab.ui.container.GridLayout');test.verifyEqual(string(editor.ScrollContainer.Scrollable),"on");
            verifyReadableRow(test,editor,"plot");diagnostic=struct('BeforeScroll',editorScrollGeometry(editor,"plotTimes"));
            editor.scrollTo("plotTimes");awaitEditorLayout(test,editor,holder,"plotTimes");
            verifyReadableRow(test,editor,"plotTimes");
            diagnostic.Ready=editorScrollGeometry(editor,"plotTimes");
            input=editor.controls("plotTimes").Input;location=getpixelposition(input,true);editor.setValue("plotTimes",[0,.1]);
            editor.configure(definition,editor.parameters(),struct(),struct(),preserveDraft=true);
            awaitEditorLayout(test,editor,holder,"plotTimes");
            test.verifyEqual(editor.controls("plotTimes").Input,input);verifyReadableRow(test,editor,"plotTimes");
            diagnostic.AfterEditAndRefresh=editorScrollGeometry(editor,"plotTimes");
            fprintf('EDITOR_SCROLL_DIAGNOSTICS %s\n',jsonencode(diagnostic));
            test.verifyEqual(getpixelposition(input,true),location,'AbsTol',2);
            editor.setFilter("algorithm");editor.setFilter("display");awaitEditorLayout(test,editor,holder,"plot");verifyReadableRow(test,editor,"plot");
            test.verifyEqual(editor.parameters().plotTimes,[0,.1]);
        end
    end
end

function [editor,definition,figure]=makeEditor(test)
figure=uifigure('Visible','off','Position',[20,20,800,600],'UserData',{});
test.addTeardown(@()deleteFigure(figure));
editor=mdemat.application.experiment.OptionEditor(figure,changedFcn=@(~,change)saveChange(figure,change));
test.addTeardown(@()deleteEditor(editor));definition=typedDefinition();
end
function fire(input)
callback=input.ValueChangedFcn;callback(input,struct());
end
function saveChange(figure,change)
value=figure.UserData;value{end+1}=change;figure.UserData=value;
end
function deleteFigure(figure)
if isgraphics(figure),delete(figure);end
end
function deleteEditor(editor)
if isvalid(editor),delete(editor);end
end
function definition=typedDefinition()
template=struct('Name',"",'Label',"",'Description',"A declared scientific input.", ...
    'Kind',"double",'NativeType',"double",'Shape',"scalar",'Default',0, ...
    'AllowEmpty',false,'Choices',[],'Integer',false,'Minimum',[],'Maximum',[], ...
    'ExclusiveMinimum',false,'ExclusiveMaximum',false,'Required',false);
nativeTemplate=struct('Name',"",'Type',"double",'Dimensions',"1,1", ...
    'Validators',"mustBeReal,mustBeFinite",'Required',false,'Choices',[], ...
    'Minimum',[],'Maximum',[],'ExclusiveMinimum',false,'ExclusiveMaximum',false,'Integer',false);
names=["integrator","dimension","methods","plot","resolution","dt","operatorA","runTests","tau0","finalTime","plotTimes"];
items=repmat(template,1,numel(names));native=repmat(nativeTemplate,1,numel(names));defaults=struct();
for k=1:numel(names)
    name=names(k);item=template;raw=nativeTemplate;item.Name=name;item.Label=name;raw.Name=name;
    switch name
        case "integrator",item.Kind="string";item.NativeType="string";item.Default="be";item.Choices=["be","sdirk2"];
        case "dimension",item.Default=2;item.Choices=[1,2,3];
        case "methods",item.Kind="string";item.NativeType="string";item.Shape="row";
            item.Default=["be","sdirk2"];item.Choices=["be","exrk4","sdirk2"];raw.Dimensions="1,:";
        case "plot",item.Kind="logical";item.NativeType="logical";item.Default=false;
        case "resolution",item.Default=12;item.Integer=true;raw.Validators="mustBeReal,mustBeFinite,mustBeInteger,mustBePositive";
        case "dt",item.AllowEmpty=true;item.Default=[];raw.Dimensions="";raw.Validators="mustBeScalarOrEmpty,mustBeReal,mustBeFinite,mustBePositive";
        case "operatorA",item.Kind="cell";item.NativeType="cell";item.Shape="any";item.Default={'left','right';'right','left'};raw.Dimensions="2,2";
        case "runTests",item.Kind="struct";item.NativeType="struct";item.Default=struct('Time',true,'Space',false);
        case "tau0",item.Default=Inf;item.Shape="any";raw.Dimensions="";raw.Validators="mustBeReal,mustBeNonnegative";
        case "finalTime",item.Default=.2;
        case "plotTimes",item.Shape="row";item.AllowEmpty=true;item.Default=[];raw.Dimensions="1,:";raw.Validators="mustBeReal,mustBeFinite,mustBeNonnegative";
    end
    raw.Type=item.NativeType;raw.Choices=item.Choices;
    if item.Kind~="double",raw.Validators="";end
    items(k)=item;native(k)=raw;defaults.(name)=item.Default;
end
definition=struct('Id',"optionEditorFixture",'Family',"parabolic", ...
    'Parameters',items,'Source',struct('Parameters',native),'SourceDefaults',defaults);
end

function definition=singleOptionDefinition(name,id,value)
definition=typedDefinition();position=find([definition.Parameters.Name]=="resolution",1);
item=definition.Parameters(position);item.Name=name;item.Label=name;item.Default=value;
native=definition.Source.Parameters(position);native.Name=name;
definition.Id=id;definition.Parameters=item;definition.Source.Parameters=native;
definition.SourceDefaults=struct();definition.SourceDefaults.(name)=value;
end

function verifyReadableRow(test,editor,name)
row=editor.controls(name);clip=getpixelposition(editor.Panel,true);card=getpixelposition(row.Panel,true);
for item={{row.Label,120,24},{row.Input,120,24},{row.Reset,40,24}}
    leaf=item{1}{1};rect=getpixelposition(leaf,true);
    test.verifyGreaterThanOrEqual(rect(3),item{1}{2},name);test.verifyGreaterThanOrEqual(rect(4),item{1}{3},name);
    test.verifyTrue(isInScrollView(editor.ScrollContainer,leaf),name);
    test.verifyGreaterThanOrEqual(rect(1),clip(1)-2,name);test.verifyGreaterThanOrEqual(rect(2),clip(2)-2,name);
    test.verifyLessThanOrEqual(rect(1)+rect(3),clip(1)+clip(3)+2,name);test.verifyLessThanOrEqual(rect(2)+rect(4),clip(2)+clip(4)+2,name);
    test.verifyGreaterThanOrEqual(rect(1),card(1)-2,name);test.verifyGreaterThanOrEqual(rect(2),card(2)-2,name);
    test.verifyLessThanOrEqual(rect(1)+rect(3),card(1)+card(3)+2,name);test.verifyLessThanOrEqual(rect(2)+rect(4),card(2)+card(4)+2,name);
end
end

function awaitEditorLayout(test,editor,holder,names)
% Native UI layout/scroll updates arrive asynchronously from the browser.
% Wait for three stable, genuinely readable geometry samples. A timeout
% retains the last rectangles and the original assertions still execute.
started=tic;stable=0;previous=struct();geometry=struct();
while toc(started)<5
    drawnow;
    panel=getpixelposition(editor.Panel,true);available=getpixelposition(holder,true);
    ready=all(abs(panel(3:4)-available(3:4))<=2);
    geometry=struct('Panel',panel,'Holder',available,'Rows',struct());
    for name=names
        row=editor.controls(name);card=getpixelposition(row.Panel,true);
        fullCard=containsWithin(panel,card);ready=ready&&fullCard;
        item=struct('Card',card,'CardFullyInside',fullCard);
        for role=["Label","Input","Reset"]
            leaf=row.(role);rect=getpixelposition(leaf,true);minimum=[120,24];
            if role=="Reset",minimum=[40,24];end
            inScroll=isInScrollView(editor.ScrollContainer,leaf);
            ready=ready&&all(rect(3:4)>=minimum)&&inScroll&& ...
                containsWithin(panel,rect)&&containsWithin(card,rect);
            item.(role)=struct('Bounds',rect,'InScrollView',inScroll);
        end
        geometry.Rows.(name)=item;
    end
    if ready&&isequaln(geometry,previous),stable=stable+1;
    elseif ready,stable=1;
    else,stable=0;end
    if stable>=3,break;end
    previous=geometry;pause(.02);
end
test.verifyTrue(stable>=3,"Native layout did not settle: "+string(jsonencode(geometry)));
end

function record=editorScrollGeometry(editor,name)
row=editor.controls(name);panel=getpixelposition(editor.Panel,true);card=getpixelposition(row.Panel,true);
record=struct('Panel',panel,'Card',card,'Input',getpixelposition(row.Input,true), ...
    'CardFullyInside',containsWithin(panel,card));
end

function yes=containsWithin(outer,inner)
yes=all(isfinite([outer,inner]))&&all(inner(3:4)>0)&& ...
    all(inner(1:2)>=outer(1:2)-2)&&all(inner(1:2)+inner(3:4)<=outer(1:2)+outer(3:4)+2);
end
